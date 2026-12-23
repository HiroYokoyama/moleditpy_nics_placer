"""
NicsPlacerDialog — ring detection, NICS probe visualisation, and ghost atom placement.

Sphere colours:
  Yellow (semi-transparent) = unselected probe position
  Red    (semi-transparent) = staged for placement (click to toggle)
  Green                     = already placed (ghost atom exists)

Workflow:
  1. Click a yellow sphere  → turns red  (staged)
  2. Click a red sphere     → turns yellow (unstaged)
  3. Press "Apply"          → places ghost atom for all red spheres
     OR press "Place All"  → stages + places everything in one shot

Ghost atom symbol options:
  Bq  — Gaussian convention
  H:  — ORCA native ghost atom notation

The 'custom_symbol' atom property is shared with XYZ Editor, Gaussian Input Generator Neo, and ORCA Input Generator Pro.
"""

import logging

import numpy as np
from PySide6.QtCore import Qt, QTimer, QObject, QEvent
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)
import pyvista as pv

try:
    import vtk
except ImportError:
    vtk = None

from . import PLUGIN_NAME, PLUGIN_VERSION, _plugin_settings, _save_plugin_settings
from .ghosts import (
    DUPLICATE_TOL,
    set_molecule,
    GHOST_SYMBOLS,
    MoleculeWatcher,
    add_ghost_atoms,
    ghost_positions,
    new_probe_positions,
    remove_ghost_atoms,
    retag_dummy_atoms,
    sync_other_windows,
)
from .nics_math import (
    NICS1_HEIGHT,
    PLANARITY_TOLERANCE,
    compute_nics_points,
    get_ring_positions,
    get_rings,
    molecular_reference_normal,
)

_GHOST_SYMBOLS = GHOST_SYMBOLS  # all recognised ghost atom labels
_PICK_DIST_SQ = 1.0  # Å² snap threshold
_SPHERE_RADIUS = 0.25
_GREEN_SPHERE_RADIUS = 0.50  # > 0.3 × H VDW (1.2 Å) so placed spheres stay visible


# ---------------------------------------------------------------------------
# Qt event filter for non-drag click detection
# ---------------------------------------------------------------------------


class _ClickFilter(QObject):
    def __init__(self, callback, parent=None):
        super().__init__(parent)
        self._callback = callback
        self._press_pos = None

    def eventFilter(self, obj, event):
        t = event.type()
        if t == QEvent.Type.MouseButtonPress:
            if event.button() == Qt.MouseButton.LeftButton:
                self._press_pos = event.position().toPoint()
        elif t == QEvent.Type.MouseButtonRelease:
            if (
                event.button() == Qt.MouseButton.LeftButton
                and self._press_pos is not None
            ):
                rel = event.position().toPoint()
                dx = rel.x() - self._press_pos.x()
                dy = rel.y() - self._press_pos.y()
                if dx * dx + dy * dy <= 25:
                    self._callback(rel.x(), rel.y(), obj)
                self._press_pos = None
        return False


# ---------------------------------------------------------------------------
# RDKit molecule helpers
# ---------------------------------------------------------------------------


# Kept under their old names: the grid window and the tests import them.
_add_bq_atoms = add_ghost_atoms
_remove_all_bq = remove_ghost_atoms


def _add_bq_atom(mol, position: np.ndarray, symbol: str = "Bq"):
    """Return a new Mol with a ghost dummy atom appended at *position*."""
    return add_ghost_atoms(mol, [position], symbol=symbol)


# ---------------------------------------------------------------------------
# Main dialog
# ---------------------------------------------------------------------------

_STATE_UNSET = "unset"  # yellow — not staged
_STATE_STAGED = "staged"  # red    — will be placed on Apply
_STATE_PLACED = "placed"  # green  — Bq atom exists in molecule


class NicsPlacerDialog(QDialog):
    """
    Dialog for visualising and placing ghost atoms (Bq for Gaussian, H: for ORCA) at NICS probe positions.

    Each NICS point has one of three states:
      unset   → yellow sphere (click to stage)
      staged  → red sphere    (click to un-stage; Apply to commit)
      placed  → green sphere  (already in molecule; Clear All to remove)
    """

    def __init__(self, context, parent=None):
        super().__init__(parent)
        self._context = context
        self._closed = False
        self.setWindowTitle(f"NICS Placer  —  {PLUGIN_NAME} v{PLUGIN_VERSION}")
        self.resize(620, 450)
        self.setWindowFlags(self.windowFlags() | Qt.WindowType.WindowMinMaxButtonsHint)

        # List of dicts: {'ring':int, 'type':str, 'pos':np.ndarray, 'state':str}
        self._nics_points: list = []
        self._error_rings: set = set()  # ring indices whose NICS calc failed
        self._ghost_symbol: str = "Bq"  # "Bq" or "H:"
        self._click_filter = None
        # Actor references for pick-detection
        self._actor_yellow = None
        self._actor_red = None
        self._actor_green = None
        # Molecule-change detection, polled every 500 ms. Watches coordinates
        # as well as identity: the host moves atoms in place.
        self._watcher = MoleculeWatcher(context.current_molecule)
        self._poll_timer = QTimer(self)
        self._poll_timer.setInterval(500)
        self._poll_timer.timeout.connect(self._check_molecule_changed)

        self._setup_ui()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------

    def _setup_ui(self):
        layout = QVBoxLayout(self)

        info = QLabel(
            "<b style='color:goldenrod'>Yellow</b> = available &nbsp;|&nbsp; "
            "<b style='color:red'>Red</b> = staged (click Apply to place) &nbsp;|&nbsp; "
            "<b style='color:green'>Green</b> = placed.  "
            "Click a sphere to toggle staging."
        )
        info.setWordWrap(True)
        layout.addWidget(info)

        sym_row = QHBoxLayout()
        sym_row.addWidget(QLabel("Ghost atom label:"))
        self._sym_combo = QComboBox()
        self._sym_combo.addItem("Bq  (Gaussian)", "Bq")
        self._sym_combo.addItem("H:  (ORCA native)", "H:")
        self._sym_combo.setToolTip(
            "Select ghost atom symbol: 'Bq' for Gaussian, 'H:' for ORCA."
        )
        self._sym_combo.currentIndexChanged.connect(self._on_symbol_changed)
        sym_row.addWidget(self._sym_combo)

        # NICS(1) is the convention, but NICS(0.5)/NICS(2) and larger heights
        # are all in use, and a puckered ring sometimes needs more clearance
        # to get the probe clear of the atoms.
        sym_row.addWidget(QLabel("   Probe height:"))
        self._height_spin = QDoubleSpinBox()
        self._height_spin.setRange(0.0, 20.0)
        self._height_spin.setSingleStep(0.5)
        self._height_spin.setDecimals(2)
        self._height_spin.setValue(NICS1_HEIGHT)
        self._height_spin.setSuffix(" A")
        self._height_spin.setToolTip(
            "Distance above and below the ring plane for the NICS(1) probes. "
            "1 A is the usual convention."
        )
        self._height_spin.valueChanged.connect(self._on_height_changed)
        sym_row.addWidget(self._height_spin)
        sym_row.addStretch()
        layout.addLayout(sym_row)

        # An ORCA "H:" ghost carries the full hydrogen basis, which perturbs
        # the shielding it is placed to measure; ORCA Input Generator Pro can
        # strip it, but only if asked.
        self._orca_hint = QLabel(
            "ORCA: an 'H:' ghost keeps a full hydrogen basis. For a clean NICS "
            "probe, set it to 'Bare' in the Per-atom Basis box of ORCA Input "
            "Generator Pro (v3.9.0+)."
        )
        self._orca_hint.setWordWrap(True)
        self._orca_hint.setStyleSheet("color: #b26b00; font-weight: bold;")
        layout.addWidget(self._orca_hint)

        # Ghosts that match none of the current probe positions: probes from
        # an earlier height, grid probes, or ghosts from another tool. They
        # are not drawn, so without this line they would be invisible.
        self._other_ghosts_label = QLabel()
        self._other_ghosts_label.setWordWrap(True)
        self._other_ghosts_label.setStyleSheet("color: #b26b00;")
        self._other_ghosts_label.setVisible(False)
        layout.addWidget(self._other_ghosts_label)

        self._table = QTableWidget()
        self._table.setColumnCount(5)
        self._table.setHorizontalHeaderLabels(
            ["Ring", "Size", "Aromatic", "Status", "Planarity"]
        )
        self._table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.Stretch
        )
        self._table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self._table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        layout.addWidget(self._table)

        # Row 1: select-and-stage helpers
        row1 = QHBoxLayout()
        btn_stage_nics0 = QPushButton("Stage NICS(0) for selected")
        btn_stage_nics0.clicked.connect(self._stage_selected_nics0)
        row1.addWidget(btn_stage_nics0)

        btn_stage_nics1 = QPushButton("Stage NICS(1)± for selected")
        btn_stage_nics1.clicked.connect(self._stage_selected_nics1)
        row1.addWidget(btn_stage_nics1)
        layout.addLayout(row1)

        # Row 2: Apply / bulk / clear
        row2 = QHBoxLayout()

        self._btn_apply = QPushButton("Apply  (place red probes)")
        self._btn_apply.setStyleSheet("font-weight:bold; padding:6px;")
        self._btn_apply.clicked.connect(self._apply_staged)
        row2.addWidget(self._btn_apply)

        btn_place_all = QPushButton("Place All")
        btn_place_all.clicked.connect(self._place_all)
        row2.addWidget(btn_place_all)

        btn_clear = QPushButton("Clear All Probes")
        btn_clear.clicked.connect(self._clear_all_bq)
        row2.addWidget(btn_clear)

        btn_refresh = QPushButton("Refresh Rings")
        btn_refresh.clicked.connect(self._load_rings)
        row2.addWidget(btn_refresh)

        row2.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        row2.addWidget(btn_close)
        layout.addLayout(row2)

    # ------------------------------------------------------------------
    # Ring detection & table
    # ------------------------------------------------------------------

    def _load_rings(self):
        mol = self._context.current_molecule
        self._watcher.reset(mol)
        self._nics_points = []
        self._error_rings = set()
        self._table.setRowCount(0)

        if not mol or not mol.GetNumConformers():
            self._show_other_ghosts(0)
            self._render_spheres()
            return

        rings = get_rings(mol)
        self._table.setRowCount(len(rings))
        # Shared "up" direction so nics1_above means the same molecular face
        # for every ring — see nics_math.orient_normal.
        try:
            reference = molecular_reference_normal(mol)
        except Exception as _e:
            logging.warning("[dialog.py] reference normal: %s", _e)
            reference = None

        for i, ring in enumerate(rings):
            try:
                pts = get_ring_positions(mol, ring["atoms"])
                nics = compute_nics_points(
                    pts, height=self._height_spin.value(), reference=reference
                )
            except Exception as _e:
                logging.warning("[dialog.py] ring %d NICS calc: %s", i, _e)
                self._error_rings.add(i)
                for col, val in enumerate(
                    [
                        str(i + 1),
                        str(len(ring["atoms"])),
                        "Yes" if ring["is_aromatic"] else "No",
                        "error",
                        "",
                    ]
                ):
                    self._table.setItem(i, col, QTableWidgetItem(val))
                continue

            for ntype, pos in (
                ("nics0", nics["nics0"]),
                ("nics1_above", nics["nics1_above"]),
                ("nics1_below", nics["nics1_below"]),
            ):
                self._nics_points.append(
                    {"ring": i, "type": ntype, "pos": pos, "state": _STATE_UNSET}
                )

            planarity = nics.get("planarity", 0.0)
            flat = planarity <= PLANARITY_TOLERANCE
            item = QTableWidgetItem(f"{planarity:.3f} Å" + ("" if flat else "  ⚠"))
            if not flat:
                item.setToolTip(
                    "Ring atoms deviate from their own best-fit plane, so "
                    '"1 Å above the ring plane" is only approximate here.'
                )
            for col, val in enumerate(
                [
                    str(i + 1),
                    str(len(ring["atoms"])),
                    "Yes" if ring["is_aromatic"] else "No",
                    "0/3",
                ]
            ):
                self._table.setItem(i, col, QTableWidgetItem(val))
            self._table.setItem(i, 4, item)

        self._sync_placed_status()
        self._render_spheres()

    def _sync_placed_status(self):
        """Mark points whose ghost atom already exists in the molecule as placed."""
        mol = self._context.current_molecule
        if not mol or not mol.GetNumConformers():
            return
        bq_pos = ghost_positions(mol)
        matched = np.zeros(len(bq_pos), dtype=bool)
        for pt in self._nics_points:
            if not len(bq_pos):
                break
            hits = ((bq_pos - pt["pos"]) ** 2).sum(axis=1) < DUPLICATE_TOL**2
            if hits.any():
                pt["state"] = _STATE_PLACED
                matched |= hits

        self._show_other_ghosts(int((~matched).sum()))
        self._update_table_status()

    def _show_other_ghosts(self, n_other: int):
        """Report ghosts that sit at none of the current probe positions."""
        if n_other <= 0:
            self._other_ghosts_label.setVisible(False)
            return
        plural = "s" if n_other != 1 else ""
        self._other_ghosts_label.setText(
            f"{n_other} other ghost atom{plural} in the molecule (from another "
            "probe height, a grid, or another tool). They are not shown here; "
            "Clear All Probes removes them too."
        )
        self._other_ghosts_label.setVisible(True)

    def _update_table_status(self):
        for ring_idx in range(self._table.rowCount()):
            if ring_idx in self._error_rings:
                continue  # keep the "error" status set in _load_rings
            pts = [p for p in self._nics_points if p["ring"] == ring_idx]
            n_placed = sum(1 for p in pts if p["state"] == _STATE_PLACED)
            n_staged = sum(1 for p in pts if p["state"] == _STATE_STAGED)
            n_total = len(pts)
            if n_total == 0:
                label = "—"
            elif n_placed == n_total:
                label = f"✓ all placed ({n_total})"
            elif n_staged:
                label = f"{n_placed} placed, {n_staged} staged"
            else:
                label = f"{n_placed}/{n_total} placed"
            self._table.setItem(ring_idx, 3, QTableWidgetItem(label))

    # ------------------------------------------------------------------
    # 3D sphere rendering
    # ------------------------------------------------------------------

    def _render_spheres(self):
        if self.__dict__.get("_closed", False):
            return
        plotter = self._context.plotter
        if plotter is None:
            return
        try:
            plotter.remove_actor("nics_yellow")
            plotter.remove_actor("nics_red")
            plotter.remove_actor("nics_green")
            self._actor_yellow = None
            self._actor_red = None
            self._actor_green = None

            def _glyph(positions, radius=_SPHERE_RADIUS):
                poly = pv.PolyData(np.array(positions, dtype=float))
                poly["r"] = [radius] * len(positions)
                return poly.glyph(geom=pv.Sphere(radius=1.0), scale="r", orient=False)

            yellow_pts = [
                p["pos"] for p in self._nics_points if p["state"] == _STATE_UNSET
            ]
            red_pts = [
                p["pos"] for p in self._nics_points if p["state"] == _STATE_STAGED
            ]
            green_pts = [
                p["pos"] for p in self._nics_points if p["state"] == _STATE_PLACED
            ]

            if yellow_pts:
                self._actor_yellow = plotter.add_mesh(
                    _glyph(yellow_pts),
                    name="nics_yellow",
                    color="gold",
                    opacity=0.55,
                    pickable=True,
                )
            if red_pts:
                self._actor_red = plotter.add_mesh(
                    _glyph(red_pts),
                    name="nics_red",
                    color="red",
                    opacity=0.60,
                    pickable=True,
                )
            if green_pts:
                self._actor_green = plotter.add_mesh(
                    _glyph(green_pts, radius=_GREEN_SPHERE_RADIUS),
                    name="nics_green",
                    color="green",
                    opacity=0.55,
                    pickable=False,
                )

            plotter.render()
        except Exception as _e:
            logging.warning("[dialog.py] _render_spheres: %s", _e)

    def _clear_actors(self):
        try:
            plotter = self._context.plotter
            if plotter:
                for name in ("nics_yellow", "nics_red", "nics_green"):
                    plotter.remove_actor(name)
                plotter.render()
        except Exception as _e:
            logging.warning("[dialog.py] _clear_actors: %s", _e)
        self._actor_yellow = self._actor_red = self._actor_green = None

    # ------------------------------------------------------------------
    # 3D click picking → toggle stage
    # ------------------------------------------------------------------

    def _enable_picking(self):
        if self._click_filter is not None:
            return  # already installed
        try:
            plotter = self._context.plotter
            if plotter is None:
                return
            self._click_filter = _ClickFilter(self._on_plotter_click, parent=self)
            plotter.installEventFilter(self._click_filter)
        except Exception as _e:
            logging.warning("[dialog.py] _enable_picking: %s", _e)

    def _disable_picking(self):
        try:
            plotter = self._context.plotter
            if plotter and self._click_filter:
                plotter.removeEventFilter(self._click_filter)
        except Exception as _e:
            logging.warning("[dialog.py] _disable_picking: %s", _e)
        self._click_filter = None

    def _on_plotter_click(self, x, y, widget):
        if vtk is None:
            return
        try:
            plotter = self._context.plotter
            if plotter is None:
                return

            # Scale Qt logical px → VTK physical px for HiDPI/Retina (macOS
            # devicePixelRatio 2); without it the pick lands toward the bottom-
            # left and you must click up-and-right. No-op on Windows/Linux.
            ratio = widget.devicePixelRatioF()
            px = x * ratio
            vtk_y = (widget.height() - y) * ratio
            picker = vtk.vtkCellPicker()
            picker.SetTolerance(0.005)
            picker.Pick(px, vtk_y, 0, plotter.renderer)
            picked = picker.GetActor()

            # Only react to yellow or red sphere actors. picked is None when
            # the click misses everything — must be excluded explicitly since
            # self._actor_red/_actor_yellow are also None when no spheres of
            # that colour are currently rendered, which would otherwise make
            # "picked nothing" falsely compare equal to "picked the (absent)
            # red actor".
            if picked is None or picked not in (self._actor_yellow, self._actor_red):
                return

            pick_pos = np.array(picker.GetPickPosition(), dtype=float)
            # Find nearest toggleable point
            best_idx = -1
            best_sq = float("inf")
            for i, pt in enumerate(self._nics_points):
                if pt["state"] == _STATE_PLACED:
                    continue
                diff = pt["pos"] - pick_pos
                sq = float(np.dot(diff, diff))
                if sq < best_sq:
                    best_sq = sq
                    best_idx = i

            if best_idx >= 0 and best_sq < _PICK_DIST_SQ:
                pt = self._nics_points[best_idx]
                pt["state"] = (
                    _STATE_UNSET if pt["state"] == _STATE_STAGED else _STATE_STAGED
                )
                self._update_table_status()
                self._render_spheres()

        except Exception as _e:
            logging.warning("[dialog.py] _on_plotter_click: %s", _e)

    # ------------------------------------------------------------------
    # Stage helpers
    # ------------------------------------------------------------------

    def sync_symbol_from_settings(self):
        """Sync combo box to the current module-level ghost symbol setting."""
        sym = _plugin_settings.get("ghost_symbol", "Bq")
        idx = self._sym_combo.findData(sym)
        if idx >= 0:
            self._sym_combo.blockSignals(True)
            self._sym_combo.setCurrentIndex(idx)
            self._sym_combo.blockSignals(False)
        self._ghost_symbol = sym
        self._update_orca_hint()

    def _on_height_changed(self, _value):
        """Recompute the probes at the new height.

        Points already committed as ghost atoms are left where they are — the
        molecule is the record of what was placed, and silently moving atoms
        under the user would be worse. They no longer match a probe, so the
        "other ghost atoms" line reports them instead.
        """
        self._load_rings()

    def _update_orca_hint(self):
        self._orca_hint.setVisible(self._ghost_symbol == "H:")

    def _on_symbol_changed(self, _index):
        self._ghost_symbol = self._sym_combo.currentData()
        self._update_orca_hint()
        _plugin_settings["ghost_symbol"] = self._ghost_symbol
        _save_plugin_settings(_plugin_settings)
        self._retag_placed_atoms(self._ghost_symbol)
        # The grid window places with the same label; left on the old one it
        # would add Bq probes to an H: molecule (or the reverse).
        sync_other_windows(self._context, self)

    def _retag_placed_atoms(self, new_symbol: str):
        """Relabel all atomic-num-0 atoms in the molecule to *new_symbol*."""
        mol = self._context.current_molecule
        if not mol:
            return
        if retag_dummy_atoms(mol, new_symbol):
            self._context.current_molecule = mol
            self._context.push_undo_checkpoint()

    def _selected_ring_indices(self) -> set:
        selected = {idx.row() for idx in self._table.selectedIndexes()}
        return selected if selected else set(range(self._table.rowCount()))

    def _stage_rings(self, ring_indices: set, types: set):
        changed = False
        for pt in self._nics_points:
            if (
                pt["ring"] in ring_indices
                and pt["type"] in types
                and pt["state"] == _STATE_UNSET
            ):
                pt["state"] = _STATE_STAGED
                changed = True
        if changed:
            self._update_table_status()
            self._render_spheres()

    def _stage_selected_nics0(self):
        self._stage_rings(self._selected_ring_indices(), {"nics0"})

    def _stage_selected_nics1(self):
        self._stage_rings(self._selected_ring_indices(), {"nics1_above", "nics1_below"})

    # ------------------------------------------------------------------
    # Placement
    # ------------------------------------------------------------------

    def _apply_staged(self):
        """Place Bq atoms for all red (staged) points."""
        if self._watcher.changed(self._context.current_molecule):
            self._load_rings()
            self._context.show_status_message(
                "Molecule changed; review and stage the rebuilt probes.", 4000
            )
            return
        staged = [pt for pt in self._nics_points if pt["state"] == _STATE_STAGED]
        if not staged:
            return
        mol = self._context.current_molecule
        if not mol:
            return
        # A probe whose spot already holds a ghost (a grid point on the ring
        # centre, say) is marked placed without adding a second copy.
        to_place, skipped = new_probe_positions(mol, [pt["pos"] for pt in staged])
        if to_place:
            set_molecule(
                self._context,
                _add_bq_atoms(mol, to_place, symbol=self._ghost_symbol),
            )
            self._context.push_undo_checkpoint()
            self._watcher.reset(self._context.current_molecule)
        for pt in staged:
            pt["state"] = _STATE_PLACED
        if skipped:
            self._context.show_status_message(
                f"{skipped} probe(s) already had a ghost atom there; not duplicated.",
                4000,
            )
        self._update_table_status()
        QTimer.singleShot(150, self._render_spheres)

    def _place_all(self):
        """Stage every unset point and immediately apply."""
        for pt in self._nics_points:
            if pt["state"] == _STATE_UNSET:
                pt["state"] = _STATE_STAGED
        self._apply_staged()

    def _clear_all_bq(self):
        mol = self._context.current_molecule
        if not mol:
            return
        new_mol = _remove_all_bq(mol)
        set_molecule(self._context, new_mol)
        self._context.push_undo_checkpoint()
        for pt in self._nics_points:
            if pt["state"] == _STATE_PLACED:
                pt["state"] = _STATE_UNSET
        self._update_table_status()
        QTimer.singleShot(150, self._render_spheres)

    # ------------------------------------------------------------------
    # Molecule-change detection
    # ------------------------------------------------------------------

    def _check_molecule_changed(self):
        try:
            if self._watcher.changed(self._context.current_molecule):
                self._load_rings()
        except Exception as _e:
            logging.warning("[dialog.py] _check_molecule_changed: %s", _e)

    # ------------------------------------------------------------------
    # Lifecycle
    # ------------------------------------------------------------------

    def _retag_bare_dummy_atoms(self):
        """Convert atomic-num-0 atoms without a recognised custom_symbol to the
        current ghost label.  These are * atoms left behind after geometry
        optimisation strips the custom_symbol property from Bq / H: atoms."""
        mol = self._context.current_molecule
        if not mol:
            return
        # First stamp any bare * atoms with a placeholder so _retag_placed_atoms
        # picks them up in one pass.
        for atom in mol.GetAtoms():
            if (atom.GetAtomicNum(), atom.GetDegree()) == (0, 0) and not (
                atom.HasProp("custom_symbol")
                and atom.GetProp("custom_symbol") in _GHOST_SYMBOLS
            ):
                atom.SetProp("custom_symbol", "")  # mark for retagging
        self._retag_placed_atoms(self._ghost_symbol)

    def showEvent(self, event):
        self._closed = False
        super().showEvent(event)
        # Sync symbol from persistent settings before loading rings
        self.sync_symbol_from_settings()
        # Retag any bare * atoms (post-optimisation) to the current ghost label
        self._retag_bare_dummy_atoms()
        # Re-initialise after being hidden (e.g. closed then re-opened via registry)
        self._watcher.reset(self._context.current_molecule)
        self._load_rings()
        self._enable_picking()
        if not self._poll_timer.isActive():
            self._poll_timer.start()

    def _cleanup(self):
        self._closed = True
        self._poll_timer.stop()
        self._disable_picking()
        self._clear_actors()

    def done(self, result):
        self._cleanup()
        super().done(result)

    def closeEvent(self, event):
        self._cleanup()
        event.accept()
