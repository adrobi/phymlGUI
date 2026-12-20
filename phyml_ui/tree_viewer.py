import copy
import io
import locale
import math
import os

import matplotlib
matplotlib.use('QtAgg')
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.collections import LineCollection

from PySide6.QtWidgets import (QVBoxLayout, QWidget, QDialog, QHBoxLayout,
                             QToolButton, QLabel, QFileDialog, QComboBox,
                             QCheckBox, QSlider, QMessageBox, QSpinBox, QInputDialog, QDoubleSpinBox, QFormLayout, QLineEdit,
                             QDialogButtonBox, QPushButton, QColorDialog)
from PySide6.QtCore import Qt
from PySide6.QtGui import QIcon
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree
from collections import Counter

from phyml_core.i18n import _t
from phyml_core.utils import resource_path


# ---------- pure helpers (unit-testable) ----------

def _read_newick_text(path):
    """Read a Newick file as UTF-8 first, falling back to the OS locale encoding."""
    try:
        with open(path, encoding='utf-8-sig') as handle:
            return handle.read()
    except UnicodeDecodeError:
        with open(path, encoding=locale.getpreferredencoding(False)) as handle:
            return handle.read()


def canonical_split(clade, all_names, anchor):
    """One-sided split representation: the side NOT containing the anchor."""
    side = frozenset(t.name for t in clade.get_terminals())
    return side if anchor not in side else frozenset(all_names - side)


def synchronize_axes(axes):
    # Match the fraction of the full view, preserving each tree's own distance units.
    for dim in ('x', 'y'):
        limits = [getattr(ax, 'get_' + dim + 'lim')() for ax in axes]
        for i, ax in enumerate(axes):
            def sync(source, i=i, dim=dim, limits=limits):
                lo, hi = limits[i]
                other_lo, other_hi = limits[1-i]
                if lo != hi:
                    a, b = getattr(source, 'get_' + dim + 'lim')()
                    factor = (other_hi - other_lo) / (hi - lo)
                    getattr(axes[1-i], 'set_' + dim + 'lim')(other_lo + (a-lo)*factor,
                                                           other_lo + (b-lo)*factor, emit=False)
            ax.callbacks.connect(dim + 'lim_changed', sync)


def taxa(tree):
    names = [t.name for t in tree.get_terminals()]
    if not all(names) or len(set(names)) != len(names):
        raise ValueError(_t('invalid_taxa'))
    return set(names)


def support_value(clade, scale):
    if clade.is_terminal():
        return None
    raw = clade.confidence if clade.confidence is not None else clade.name
    try:
        # IQ-TREE writes SH-aLRT/UFBoot, in that order.
        values = str(raw).split('/')
        value = float(values[0 if scale == 'sh' else -1])
        return value * 100 if scale == 'fraction' else value
    except (ValueError, TypeError):
        return None


def tree_splits(tree):
    """All non-trivial splits of an unrooted tree, canonically represented."""
    names = taxa(tree)
    anchor = min(names)
    splits = set()
    for cl in tree.get_nonterminals():
        side = canonical_split(cl, names, anchor)
        if 1 < len(side) < len(names) - 1:
            splits.add(side)
    return splits


def consensus_tree(trees, cutoff):
    # Count unrooted splits by taxon name. Input traversal orders can differ.
    names = taxa(trees[0])
    counts = Counter()
    for tree in trees:
        if taxa(tree) != names:
            raise ValueError(_t('invalid_taxa'))
        counts.update(tree_splits(tree))
    groups = {frozenset([name]): Clade(name=name) for name in sorted(names)}
    for side in sorted(counts, key=lambda group: (len(group), sorted(group))):
        count = counts[side]
        if 2 * count <= len(trees) or 100 * count < cutoff * len(trees):
            continue
        children = [key for key in groups if key <= side]
        groups[side] = Clade(confidence=100 * count / len(trees),
                             clades=[groups.pop(key) for key in children])
    return Tree(root=Clade(clades=list(groups.values())), rooted=False)


def rf_distance(tree_a, tree_b):
    """Robinson–Foulds distance and its normalized value [0..1]."""
    if taxa(tree_a) != taxa(tree_b):
        raise ValueError(_t('invalid_taxa'))
    a, b = tree_splits(tree_a), tree_splits(tree_b)
    raw = len(a ^ b)
    norm = raw / (len(a) + len(b)) if a or b else 0.0
    return raw, norm


# --- Embeddable tree visualization widget ---
class TreeViewerWidget(QWidget):
    """Custom tree renderer with three layouts, support threshold
    highlighting, clade collapsing, outgroup rerooting, consensus and
    RF comparison. Zoom/pan tool state is visible on the buttons."""

    LAYOUTS = ('rect', 'slanted', 'circle')

    def __init__(self, parent=None):
        super().__init__(parent)
        self.figure = Figure()
        self.figure.patch.set_facecolor('#FFFFFF')
        self.canvas = FigureCanvas(self.figure)
        self.nav = NavigationToolbar2QT(self.canvas, self)  # hidden: drives zoom/pan
        self.nav.setVisible(False)
        self.ax = self.figure.add_subplot(111)
        self.tree = None
        self.tree_title = ""
        self.tree_path = ""
        self.layout = 'rect'
        self.show_supports = True
        self.threshold = 0          # 0 = highlighting off
        self.show_grid = True
        self.plot_style = dict(line=1.5, support=7, dpi=300, title='', ink='', accent='', paper=False, italic=False)
        self.outgroup = None
        self._collapsed = set()     # frozensets of terminal names
        self._coords = None         # (tree, coords) of the last render
        self._leaf_order = []
        self._text = '#424242'      # branch / label color, set per theme
        self._accent = '#1E9E6A'
        self._bg = '#FFFFFF'

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)

        tools = QHBoxLayout()
        self.btn_home = QToolButton(); self.btn_home.setText(_t("tree_home"))
        self.btn_zoom = QToolButton(); self.btn_zoom.setText(_t("tree_zoom"))
        self.btn_zoom.setCheckable(True)
        self.btn_pan = QToolButton(); self.btn_pan.setText(_t("tree_pan"))
        self.btn_pan.setCheckable(True)
        self.btn_save = QToolButton(); self.btn_save.setText(_t("tree_export"))
        self.mode_label = QLabel("—")
        self.mode_label.setStyleSheet('font-weight: 600;')
        self.btn_home.clicked.connect(self._home)
        self.btn_zoom.clicked.connect(lambda: (self.nav.zoom(), self._sync_tools()))
        self.btn_pan.clicked.connect(lambda: (self.nav.pan(), self._sync_tools()))
        self.btn_save.clicked.connect(self._export)
        for w in (self.btn_home, self.btn_zoom, self.btn_pan, self.btn_save):
            tools.addWidget(w)
        self.conflicts = {}
        self._signal_rows = []
        self.biased_taxa = set()
        self._root_clade_targets = None
        self._root_note = ''
        self.signal_toggle = QCheckBox(_t('signal_tab'))
        self.signal_toggle.setChecked(True)
        self.signal_toggle.setToolTip(_t('conflict_legend'))
        self.signal_toggle.hide()
        self.signal_toggle.toggled.connect(lambda _: self._rerender())
        tools.addWidget(self.signal_toggle)
        self.signal_metric_combo = QComboBox()
        self.signal_metric_combo.addItem('sCF', 'scf')
        self.signal_metric_combo.addItem('sCF_L', 'scfl')
        self.signal_metric_combo.hide()
        self.signal_metric_combo.currentIndexChanged.connect(self._rebuild_conflicts)
        tools.addWidget(self.signal_metric_combo)
        self.comp_toggle = QCheckBox(_t('comp_tab'))
        self.comp_toggle.setChecked(True)
        self.comp_toggle.setToolTip(_t('comp_legend'))
        self.comp_toggle.hide()
        self.comp_toggle.toggled.connect(lambda _: self._rerender())
        tools.addWidget(self.comp_toggle)
        tools.addStretch(1)
        self.edit_style = QToolButton()
        self.edit_style.setText(_t('style'))
        self.edit_style.clicked.connect(self._style_dialog)
        tools.addWidget(self.edit_style)
        tools.addWidget(self.mode_label)
        layout.addLayout(tools)

        opts = QHBoxLayout()
        self.layout_combo = QComboBox()
        self.layout_combo.addItem(_t("tree_layout_rect"), 'rect')
        self.layout_combo.addItem(_t("tree_layout_slant"), 'slanted')
        self.layout_combo.addItem(_t("tree_layout_circ"), 'circle')
        self.layout_combo.currentIndexChanged.connect(
            lambda _: self.set_layout(self.layout_combo.currentData()))
        self.chk_supports = QCheckBox(_t("tree_supports"))
        self.chk_supports.setChecked(True)
        self.chk_supports.toggled.connect(
            lambda on: (setattr(self, 'show_supports', on), self._rerender()))
        self.threshold_slider = QSlider(Qt.Horizontal)
        self.threshold_slider.setRange(0, 100)
        self.threshold_slider.setValue(0)
        self.threshold_slider.setMaximumWidth(120)
        self.threshold_slider.valueChanged.connect(self._threshold_changed)
        self.threshold_label = QLabel(_t("tree_threshold").format(0))
        self.chk_grid = QCheckBox(_t("tree_grid"))
        self.chk_grid.setChecked(True)
        self.chk_grid.toggled.connect(
            lambda on: (setattr(self, 'show_grid', on), self._rerender()))
        self.outgroup_combo = QComboBox()
        self.outgroup_combo.setMinimumWidth(110)
        self.outgroup_combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.outgroup_combo.currentIndexChanged.connect(self._outgroup_changed)
        self.btn_consensus = QToolButton(); self.btn_consensus.setText(_t("btn_consensus"))
        self.btn_consensus.clicked.connect(self._consensus)
        self.btn_compare = QToolButton(); self.btn_compare.setText(_t("btn_compare"))
        self.btn_compare.clicked.connect(self._compare)

        opts.addWidget(QLabel(_t("tree_layout")))
        opts.addWidget(self.layout_combo)
        opts.addWidget(self.chk_supports)
        opts.addWidget(self.threshold_label)
        opts.addWidget(self.threshold_slider)
        opts.addWidget(self.chk_grid)
        opts.addStretch(1)
        layout.addLayout(opts)
        opts = QHBoxLayout()
        self.scale_combo = QComboBox()
        for label, key in [('% / UFBoot', 'percent'), ('0–1', 'fraction'), ('SH-aLRT', 'sh'),
                           (_t('raw_stat'), 'statistic')]:
            self.scale_combo.addItem(label, key)
        self.scale_combo.currentIndexChanged.connect(self._scale_changed)
        self.font_size = QSpinBox()
        self.font_size.setRange(5, 28)
        self.font_size.setValue(8)
        self.font_size.setSuffix(' pt')
        self.rotation = QSpinBox()
        self.rotation.setRange(-180, 180)
        self.rotation.setSuffix('°')
        for widget in (self.font_size, self.rotation):
            widget.valueChanged.connect(self._rerender)
        tools.insertWidget(4, self.font_size)
        tools.insertWidget(5, self.rotation)
        self.scale_combo.setMaximumWidth(145)
        self.scale_combo.setToolTip(_t('scale_tip'))
        opts.addWidget(self.scale_combo)
        self.canvas.setToolTip(_t('clade_tip'))
        opts.addWidget(QLabel(_t("tree_outgroup")))
        opts.addWidget(self.outgroup_combo)
        opts.addWidget(self.btn_consensus)
        opts.addWidget(self.btn_compare)
        layout.addLayout(opts)

        layout.addWidget(self.canvas, 1)
        self.canvas.mpl_connect('button_press_event', self._on_click)
        self._draw_empty_hint()

    # ---------- toolbar plumbing ----------

    def _sync_tools(self):
        mode = self.nav.mode or ''
        self.btn_zoom.setChecked(mode == 'zoom rect')
        self.btn_pan.setChecked(mode == 'pan/zoom')
        if mode == 'zoom rect':
            self.mode_label.setText(_t("tree_zoom"))
        elif mode == 'pan/zoom':
            self.mode_label.setText(_t("tree_pan"))
        else:
            self.mode_label.setText('—')

    def _home(self):
        self.nav.home()
        self._sync_tools()

    def _style_dialog(self):
        dialog = QDialog(self)
        dialog.setWindowTitle(_t('style'))
        form = QFormLayout(dialog)
        options = dict(self.plot_style)
        title = QLineEdit(options['title'])
        title.setPlaceholderText(self.tree_title)
        form.addRow(_t('tree_title'), title)
        controls = {}
        for key, low, high in [('line', .25, 8), ('support', 5, 28), ('dpi', 72, 1200)]:
            control = QDoubleSpinBox() if key == 'line' else QSpinBox()
            control.setRange(low, high)
            control.setSingleStep(.25 if key == 'line' else 1)
            control.setValue(options[key])
            controls[key] = control
            form.addRow(_t('style_' + key), control)
        for key in ('paper', 'italic'):
            box = QCheckBox(_t('style_' + key))
            box.setChecked(options[key])
            controls[key] = box
            form.addRow(box)
        for key in ('ink', 'accent'):
            button = QPushButton(options[key] or _t('rx_auto'))
            def choose(checked=False, key=key, button=button):
                color = QColorDialog.getColor(parent=dialog)
                if color.isValid():
                    options[key] = color.name()
                    button.setText(color.name())
            button.clicked.connect(choose)
            form.addRow(_t('style_' + key), button)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel | QDialogButtonBox.Reset)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        def reset():
            self.plot_style = dict(line=1.5, support=7, dpi=300, title='', ink='', accent='', paper=False, italic=False)
            dialog.reject()
            self._rerender()
        buttons.button(QDialogButtonBox.Reset).clicked.connect(reset)
        form.addRow(buttons)
        if dialog.exec():
            for key, control in controls.items():
                options[key] = control.isChecked() if isinstance(control, QCheckBox) else control.value()
            self.plot_style = dict(options, title=title.text())
            self._rerender()

    def _export(self):
        path, sel = QFileDialog.getSaveFileName(
            self, _t("tree_export"),
            os.path.splitext(os.path.basename(self.tree_path or 'tree'))[0],
            "PNG (*.png);;SVG (*.svg);;PDF (*.pdf);;Newick (*.nwk)")
        if not path:
            return
        ext = sel.strip('()').split('*.')[-1].rstrip(')')
        if not path.lower().endswith('.' + ext):
            path += '.' + ext
        try:
            if ext == 'nwk':
                if self.tree is not None:
                    Phylo.write(self._prep_tree(), path, 'newick', format_branch_length='%.15g',
                                format_confidence='%.15g')
                return
            self.figure.savefig(path, dpi=self.plot_style['dpi'], bbox_inches='tight',
                                facecolor=self.figure.get_facecolor())
        except Exception as e:
            QMessageBox.warning(self, _t("tree_export"), str(e))

    def set_colors(self, text, accent, bg):
        """Theme-aware rendering colors; re-renders the current tree."""
        self._text, self._accent, self._bg = text, accent, bg
        self.figure.patch.set_facecolor(bg)
        self._rerender()

    # ---------- options handlers ----------

    def set_layout(self, name):
        if name in self.LAYOUTS:
            self.layout = name
            self._rerender()

    def _scale_changed(self):
        enabled = self.scale_combo.currentData() != 'statistic'
        self.threshold_slider.setEnabled(enabled)
        if not enabled:
            self.threshold_slider.setValue(0)
        self._rerender()

    def set_conflicts(self, rows):
        self._signal_rows = list(rows or [])
        has_scfl = any('sCF_L' in r for r in self._signal_rows)
        has_gcf = any('gCF' in r for r in self._signal_rows)
        prev = self.signal_metric_combo.currentData()
        self.signal_metric_combo.blockSignals(True)
        self.signal_metric_combo.clear()
        self.signal_metric_combo.addItem('sCF', 'scf')
        if has_scfl:
            self.signal_metric_combo.addItem('sCF_L', 'scfl')
        if has_gcf:
            self.signal_metric_combo.addItem('gCF', 'gcf')
        idx = self.signal_metric_combo.findData(prev)
        self.signal_metric_combo.setCurrentIndex(idx if idx >= 0 else 0)
        self.signal_metric_combo.setVisible(self.signal_metric_combo.count() > 1)
        self.signal_metric_combo.blockSignals(False)
        self._rebuild_conflicts()

    def _rebuild_conflicts(self):
        from urllib.parse import unquote
        self.conflicts.clear()
        if self.tree is None:
            self.signal_toggle.hide()
            return
        metric = self.signal_metric_combo.currentData()
        if metric == 'scfl':
            keys = ('sCF_L', 'sDF1_L', 'sDF2_L')
        elif metric == 'gcf':
            keys = ('gCF', 'gDF1', 'gDF2')
        else:
            keys = ('sCF', 'sDF1', 'sDF2')
        names = taxa(self.tree)
        anchor = min(names)
        for row in self._signal_rows:
            try:
                groups = [{unquote(x) for x in row[key].split(',')} for key in 'ABCD']
                cf, d1, d2 = (float(row[k]) for k in keys)
            except (TypeError, ValueError, KeyError, AttributeError):
                continue
            if set.union(*groups) != names or sum(map(len, groups)) != len(names):
                continue
            side = groups[0] | groups[1]
            split = frozenset(names - side if anchor in side else side)
            if max(d1, d2) > cf:
                self.conflicts[split] = '#d44840'
            elif cf < 50.:
                self.conflicts[split] = '#d89518'
        self.signal_toggle.setVisible(bool(self.conflicts))
        self._rerender()

    def set_composition(self, rows):
        self.biased_taxa = {
            str(r['taxon']) for r in (rows or [])
            if str(r.get('status', '')).lower() == 'failed' and r.get('taxon')
        }
        self.comp_toggle.setVisible(bool(self.biased_taxa))
        self._rerender()

    def reroot_on_candidate(self, row):
        if self.tree is None or not isinstance(row, dict):
            return False
        names = taxa(self.tree)

        def parse_side(text):
            raw = str(text or '').strip()
            truncated = '(+' in raw
            if truncated:
                raw = raw.split('(+', 1)[0].strip()
            items = [x.strip() for x in raw.split(',') if x.strip() in names]
            return items, truncated

        left, left_trunc = parse_side(row.get('left_taxa', ''))
        right, right_trunc = parse_side(row.get('right_taxa', ''))
        targets = None
        if left and not left_trunc and len(left) < len(names):
            targets = left
        elif right and not right_trunc and len(right) < len(names):
            targets = right
        elif left and len(left) < len(names):
            targets = left
        elif right and len(right) < len(names):
            targets = right
        if not targets:
            return False
        self._root_clade_targets = tuple(targets)
        prob = row.get('root_prob')
        edge = row.get('edge', '')
        self._root_note = _t('root_overlay_note').format(
            edge, f'{float(prob):.3f}' if prob not in (None, '') else 'n/a'
        )
        self.outgroup_combo.blockSignals(True)
        self.outgroup_combo.setCurrentIndex(0)
        self.outgroup = None
        self.outgroup_combo.blockSignals(False)
        self._rerender()
        return True

    def clear_tree(self):
        self.conflicts.clear()
        self._signal_rows = []
        self.biased_taxa.clear()
        self._root_clade_targets = None
        self._root_note = ''
        self.signal_toggle.hide()
        self.signal_metric_combo.hide()
        self.comp_toggle.hide()
        self.tree = self._coords = None
        self.tree_title = self.tree_path = ''
        self.plot_style['title'] = ''
        self._collapsed.clear()
        self._fill_outgroup_combo()
        self.nav.update()
        self._leaf_order = []
        self.figure.set_facecolor(self._bg)
        self._draw_empty_hint()

    def _threshold_changed(self, value):
        self.threshold = value
        self.threshold_label.setText(_t("tree_threshold").format(value))
        self._rerender()

    def _outgroup_changed(self):
        data = self.outgroup_combo.currentData()
        self.outgroup = data if data else None
        self._root_clade_targets = None
        self._root_note = ''
        self._rerender()

    # ---------- data loading ----------

    def load_tree(self, tree_path):
        try:
            self.clear_tree()
            self.tree = Phylo.read(io.StringIO(_read_newick_text(tree_path)), "newick")
            self.tree_path = tree_path
            self.tree_title = os.path.basename(tree_path)
            self._collapsed.clear()
            self._fill_outgroup_combo()
            self._rerender()
            self._home()
        except Exception as e:
            self._draw_error(e)

    def load_tree_object(self, tree, title):
        self.clear_tree()
        self.tree = tree
        self.tree_path = ""
        self.tree_title = title
        self._collapsed.clear()
        self._fill_outgroup_combo()
        self._rerender()
        self._home()

    def _fill_outgroup_combo(self):
        self.outgroup_combo.blockSignals(True)
        self.outgroup_combo.clear()
        self.outgroup_combo.addItem(_t("tree_outgroup_none"), None)
        if self.tree is not None:
            for t in sorted(self.tree.get_terminals(), key=lambda x: x.name or ''):
                self.outgroup_combo.addItem(t.name, t.name)
        self.outgroup_combo.blockSignals(False)
        self.outgroup = None

    # ---------- consensus & RF ----------

    def _consensus(self):
        start_dir = os.path.dirname(self.tree_path) if self.tree_path else ""
        path, _ = QFileDialog.getOpenFileName(
            self, _t("btn_consensus"), start_dir, "Bootstrap trees (*_boot_trees.txt);;Newick (*.txt *.tree *.nwk);;All files (*.*)")
        if not path:
            return
        try:
            trees = list(Phylo.parse(io.StringIO(_read_newick_text(path)), 'newick'))
            if not trees:
                raise ValueError("no trees in file")
            cutoff, ok = QInputDialog.getInt(self, _t('btn_consensus'), _t('consensus_cutoff'), 50, 50, 100)
            if not ok:
                return
            cons = consensus_tree(trees, cutoff)
            self.scale_combo.setCurrentIndex(0)
            self.load_tree_object(cons, _t("consensus_from").format(len(trees)))
        except Exception as e:
            QMessageBox.warning(self, _t("btn_consensus"), str(e))

    def _compare(self):
        a_path, _ = QFileDialog.getOpenFileName(self, _t("tree_pick1"), "", "Newick (*.txt *.tree *.nwk);;All files (*.*)")
        if not a_path:
            return
        b_path, _ = QFileDialog.getOpenFileName(self, _t("tree_pick2"), os.path.dirname(a_path), "Newick (*.txt *.tree *.nwk);;All files (*.*)")
        if not b_path:
            return
        try:
            trees = [Phylo.read(io.StringIO(_read_newick_text(p)), 'newick') for p in (a_path, b_path)]
            raw, norm = rf_distance(*trees)
            dialog = QDialog(self)
            dialog.resize(1000, 670)
            dialog.setWindowTitle(_t('rf_title'))
            layout = QVBoxLayout(dialog)
            layout.addWidget(QLabel(_t('rf_result').format(raw, norm)))
            shared = QCheckBox(_t('common_only'))
            layout.addWidget(shared)
            canvas = FigureCanvas(Figure())
            toolbar = NavigationToolbar2QT(canvas, dialog)
            layout.addWidget(toolbar)
            layout.addWidget(canvas)
            names = taxa(trees[0])
            common = tree_splits(trees[0]) & tree_splits(trees[1])

            def draw():
                canvas.figure.clear()
                toolbar.update()
                axes = []
                for i, (source, path) in enumerate(zip(trees, (a_path, b_path))):
                    tree = copy.deepcopy(source)
                    tree.root_with_outgroup(min(names))
                    tree.ladderize()
                    ax = canvas.figure.add_subplot(1, 2, i + 1)
                    axes.append(ax)
                    for cl in tree.find_clades(order='postorder'):
                        side = canonical_split(cl, names, min(names))
                        unique = 1 < len(side) < len(names)-1 and side not in common
                        cl.color = ('#d44840', '#1866cf')[i] if unique else '#667587'
                    if shared.isChecked():
                        tree.collapse_all(lambda c: c.color.to_hex() != '#667587')
                    Phylo.draw(tree, axes=ax, do_show=False, show_confidence=False)
                    ax.set_title(os.path.basename(path))
                    ax.set_axis_off()
                synchronize_axes(axes)
                canvas.figure.tight_layout()
                canvas.draw_idle()
            shared.toggled.connect(draw)
            draw()
            dialog.exec()
        except Exception as e:
            QMessageBox.warning(self, _t("rf_title"), str(e))

    # ---------- collapsing ----------

    def collapse_clade(self, names):
        """Toggle collapse for the clade spanned exactly by these names."""
        key = frozenset(names)
        if key in self._collapsed:
            self._collapsed.discard(key)
        else:
            self._collapsed.add(key)
        self._rerender()

    def _on_click(self, event):
        if (event.dblclick or event.button == 3) and event.inaxes == self.ax and self._coords:
            clade_names = self._clade_at(event.xdata, event.ydata)
            if clade_names and 1 < len(clade_names) < len(self._leaf_order):
                if event.button == 3:
                    tree, coords = self._coords
                    clade = tree.common_ancestor(list(clade_names))
                    points = [coords[id(c)] for c in clade.find_clades() if id(c) in coords]
                    if self.layout == 'circle':
                        points = [(r * math.cos(a), r * math.sin(a)) for r, a in points]
                    self.nav.push_current()
                    for values, setter in zip(zip(*points), (self.ax.set_xlim, self.ax.set_ylim)):
                        pad = max((max(values) - min(values)) * .2, 1e-6)
                        setter(min(values)-pad, max(values)+pad)
                    self.canvas.draw_idle()
                else:
                    self.collapse_clade(clade_names)

    # ---------- layout computation ----------

    def _prep_tree(self):
        t = self.tree
        targets = self._root_clade_targets or ((self.outgroup,) if self.outgroup else None)
        if targets:
            try:
                t = copy.deepcopy(self.tree)
                names = taxa(t)
                anchor = min(names)
                labels = {}
                for cl in t.get_nonterminals():
                    if cl is not t.root and (cl.confidence is not None or cl.name):
                        labels[canonical_split(cl, names, anchor)] = (cl.confidence, cl.name)
                if len(targets) == 1:
                    t.root_with_outgroup(targets[0])
                else:
                    t.root_with_outgroup(*targets)
                for cl in t.get_nonterminals():
                    cl.confidence, cl.name = labels.get(canonical_split(cl, names, anchor), (None, None))
            except Exception:
                t = self.tree
        return t

    def _compute_layout(self, tree):
        """Assign (x, y) or (r, angle) to every displayed node.
        Collapsed clades become single display leaves."""
        leaves = tree.get_terminals()
        n = len(leaves)

        def is_collapsed(cl):
            return frozenset(t.name for t in cl.get_terminals()) in self._collapsed

        display_leaves = []
        def walk(cl):
            if cl.is_terminal() or is_collapsed(cl):
                display_leaves.append(cl)
                return
            for c in cl.clades:
                walk(c)
        walk(tree.root)

        y_of = {}
        for i, cl in enumerate(display_leaves):
            y_of[id(cl)] = (n - 1 - i) if self.layout != 'circle' else None
        # circular: angle per display leaf
        m = len(display_leaves)
        ang_of = {id(cl): (i + 0.5) / m * 2 * 3.141592653589793
                  for i, cl in enumerate(display_leaves)}

        unit_edges = not any(c.branch_length for c in tree.find_clades())

        def depth(cl, parent_d):
            if unit_edges:
                return parent_d + int(cl is not tree.root)
            return parent_d + (cl.branch_length or 0.0)

        coords = {}      # id(clade) -> (x, y) or (r, ang)
        max_x = [0.0]

        def assign(cl, pd):
            x = depth(cl, pd)
            max_x[0] = max(max_x[0], x)
            if id(cl) in y_of or id(cl) in ang_of:
                if self.layout == 'circle':
                    coords[id(cl)] = (x, ang_of[id(cl)])
                else:
                    coords[id(cl)] = (x, y_of[id(cl)])
                return coords[id(cl)]
            child_pos = [assign(c, x) for c in cl.clades]
            if self.layout == 'circle':
                # radius = the node's own cumulative depth (rightward growth);
                # angle = middle of the shortest arc covering all children,
                # i.e. the full circle minus the widest gap between neighbours
                two_pi = 2 * math.pi
                angs = sorted(p[1] for p in child_pos)
                if len(angs) == 1:
                    mid = angs[0]
                else:
                    gap, start = max(((angs[i] - angs[i - 1]) % two_pi, angs[i])
                                     for i in range(len(angs)))
                    mid = (start + (two_pi - gap) / 2) % two_pi
                coords[id(cl)] = (x, mid)
            else:
                # x = the node's own cumulative depth: every branch grows rightward
                y_c = sum(p[1] for p in child_pos) / len(child_pos)
                coords[id(cl)] = (x, y_c)
            return coords[id(cl)]

        assign(tree.root, 0.0)
        self._leaf_order = [cl.name or '' for cl in display_leaves]
        return coords, max_x[0], display_leaves

    # ---------- rendering ----------

    def _rerender(self):
        if self.tree is None:
            return
        try:
            self._render()
        except Exception as e:
            self._draw_error(e)

    @staticmethod
    def _nice_ticks(vmax):
        """1-2-5 progression ticks covering (0, vmax] with ~5 steps."""
        if vmax <= 0:
            return []
        raw = vmax / 5.0
        mag = 10 ** math.floor(math.log10(raw)) if raw > 0 else 1
        step = 10 * mag
        for m in (1, 2, 5):
            if m * mag >= raw:
                step = m * mag
                break
        ticks, t = [], step
        while t < vmax * 1.001:
            ticks.append(t)
            t += step
        return ticks

    def _render(self):
        self.ax.clear()
        self._coords = None
        tree = self._prep_tree()
        coords, max_x, display_leaves = self._compute_layout(tree)
        self._coords = (tree, coords)
        text = self.plot_style['ink'] or ('#18232b' if self.plot_style['paper'] else self._text)
        accent = self.plot_style['accent'] or self._accent
        bg = '#ffffff' if self.plot_style['paper'] else self._bg
        self.figure.set_facecolor(bg)
        self.ax.set_facecolor(bg)
        faint = '#9AA0A6'
        grid_c = '#AEB4BB'

        def support_of(cl):
            return support_value(cl, self.scale_combo.currentData())

        def fmt_support(s):
            return f"{s:.5g}"

        overlay = self.conflicts if self.signal_toggle.isChecked() else {}
        names = taxa(tree) if overlay else set()
        anchor = min(names) if names else None

        def edge_color(cl):
            if overlay and not cl.is_terminal():
                color = overlay.get(canonical_split(cl, names, anchor))
                if color:
                    return color
            s = support_of(cl)
            if self.threshold > 0 and s is not None:
                return accent if s >= self.threshold else faint
            return text

        segments, colors, support_pos = [], [], []
        circ = self.layout == 'circle'

        def draw_edges(cl, parent_pos):
            x, a = coords[id(cl)]
            if circ:
                cx, cy = x * math.cos(a), x * math.sin(a)
                segments.append([parent_pos, (cx, cy)])
                colors.append(edge_color(cl))
                if not cl.is_terminal():
                    mx, my = (parent_pos[0] + cx) / 2, (parent_pos[1] + cy) / 2
                    support_pos.append((mx, my, cl))
                for c in cl.clades:
                    draw_edges(c, (cx, cy))
            else:
                x, y = coords[id(cl)]
                px, py = parent_pos
                if self.layout == 'rect':
                    segments.append([(px, py), (px, y)])   # elbow at parent's x
                    segments.append([(px, y), (x, y)])
                    colors.append(edge_color(cl)); colors.append(edge_color(cl))
                    if not cl.is_terminal():
                        support_pos.append(((px + x) / 2, y, cl))
                else:
                    segments.append([(px, py), (x, y)])
                    colors.append(edge_color(cl))
                    if not cl.is_terminal():
                        support_pos.append(((px + x) / 2, (py + y) / 2, cl))
                for c in cl.clades:
                    draw_edges(c, (x, y))

        root = tree.root
        rx, ra = coords[id(root)]
        if circ:
            cx, cy = rx * math.cos(ra), rx * math.sin(ra)
            segments.append([(0.0, 0.0), (cx, cy)])
            colors.append(edge_color(root))
            for c in root.clades:
                draw_edges(c, (cx, cy))
        elif self.layout == 'rect':
            segments.append([(0.0, ra), (rx, ra)])
            colors.append(edge_color(root))
            for c in root.clades:
                draw_edges(c, (rx, ra))
        else:  # slanted: children radiate from the origin point
            for c in root.clades:
                draw_edges(c, (0.0, ra))

        # ---- distance grid (drawn manually: set_axis_off hides ax.grid) ----
        ticks = self._nice_ticks(max_x)
        ys = [p[1] for p in coords.values()]
        if circ:
            lim = max_x * 1.18
            y_min, y_max = -lim, lim
        else:
            y_min, y_max = min(ys), max(ys)
        if self.show_grid and any(c.branch_length for c in tree.find_clades()):
            import matplotlib.patches as mpatches
            for t in ticks:
                if circ:
                    self.ax.add_patch(mpatches.Circle(
                        (0, 0), t, fill=False, linestyle=':', linewidth=0.7,
                        color=grid_c, alpha=0.85, zorder=0))
                    self.ax.text(t, max_x * 0.03, f"{t:g}", fontsize=6.5,
                                 color=faint, ha='left', va='bottom', zorder=1)
                else:
                    self.ax.plot([t, t], [y_min, y_max + 0.6], linestyle=':',
                                 linewidth=0.7, color=grid_c, alpha=0.9, zorder=0)
                    self.ax.text(t, y_min - 0.35, f"{t:g}", fontsize=7,
                                 color=faint, ha='center', va='top', zorder=1)
            if not circ and ticks:
                self.ax.text(max_x / 2, y_min - 0.9, _t("tree_axis_label"),
                             fontsize=7, color=faint, ha='center', va='top')

        self.ax.add_collection(LineCollection(segments, colors=colors,
                                              linewidths=self.plot_style['line'], zorder=2))

        # ---- leaf labels ----
        leaf_anchors = []
        highlight_comp = self.comp_toggle.isChecked() and bool(self.biased_taxa)
        for cl in display_leaves:
            x, a = coords[id(cl)]
            biased = highlight_comp and (cl.name in self.biased_taxa)
            leaf_color = '#d44840' if biased else text
            leaf_weight = 'bold' if biased else 'normal'
            if circ:
                lx, ly = (x + max_x * 0.025) * math.cos(a), (x + max_x * 0.025) * math.sin(a)
                ha = 'left' if math.cos(a) >= 0 else 'right'
                self.ax.text(lx, ly, cl.name or '', fontsize=self.font_size.value(), rotation=self.rotation.value(), fontstyle='italic' if self.plot_style['italic'] else 'normal', fontweight=leaf_weight, color=leaf_color,
                             ha=ha, va='center', zorder=4)
            else:
                lx = x + max_x * 0.012
                self.ax.text(lx, a, cl.name or '', fontsize=self.font_size.value(), rotation=self.rotation.value(), fontstyle='italic' if self.plot_style['italic'] else 'normal', fontweight=leaf_weight,
                             color=leaf_color, va='center', zorder=4)
                leaf_anchors.append((lx, a))

        # ---- support labels at branch midpoints, nudged apart ----
        if self.show_supports:
            placed = list(leaf_anchors)  # never overlap a taxon label either
            for x, y, cl in sorted(support_pos, key=lambda p: -p[1]):
                s = support_of(cl)
                if s is None:
                    continue
                yy = y
                for px_, py_ in placed:
                    if abs(px_ - x) < max_x * 0.25 and abs(py_ - yy) < 0.5:
                        yy = py_ + 0.5
                placed.append((x, yy))
                strong = self.threshold > 0 and s >= self.threshold
                label = cl.name if cl.name and '/' in cl.name else fmt_support(s)
                self.ax.text(x, yy + 0.14, label, fontsize=self.plot_style['support'],
                             color=accent if strong else text, style='italic',
                             ha='center', va='bottom', zorder=5,
                             bbox=dict(boxstyle='round,pad=0.12', fc=bg,
                                       ec='none', alpha=0.85))

        # ---- limits with proportional padding ----
        self.ax.set_axis_off()
        if circ:
            self.ax.set_xlim(-lim, lim); self.ax.set_ylim(-lim, lim)
            self.ax.set_aspect('equal')
        else:
            pad_x = max_x * 0.45 if display_leaves else max_x * 0.05
            self.ax.set_xlim(-max_x * 0.02, max_x + pad_x)
            self.ax.set_ylim(y_min - 1.2, y_max + 0.9)
        title = self.plot_style['title'] or self.tree_title
        notes = []
        if self._root_note:
            notes.append(self._root_note)
        if overlay:
            notes.append(_t('conflict_legend'))
        if highlight_comp:
            notes.append(_t('comp_legend'))
        if notes:
            title += '\n' + '\n'.join(notes)
        self.ax.set_title(title, fontsize=9 if notes else 10, pad=8, color=text)
        self.figure.tight_layout()
        self.canvas.draw_idle()

    def _clade_at(self, x, y):
        """Innermost displayed clade whose bbox contains the point."""
        if not self._coords:
            return None
        tree, coords = self._coords
        best = None

        def to_xy(p):
            if self.layout == 'circle':
                return (p[0] * math.cos(p[1]), p[0] * math.sin(p[1]))
            return (p[0], p[1])

        def walk(cl):
            nonlocal best
            if cl.is_terminal():
                return
            xs, ys = [], []
            def collect(c):
                if id(c) in coords:
                    px, py = to_xy(coords[id(c)])
                    xs.append(px); ys.append(py)
                for c2 in c.clades:
                    collect(c2)
            collect(cl)
            if xs and min(xs) - 1e-9 <= x <= max(xs) + 1e-9 and min(ys) - 1e-9 <= y <= max(ys) + 1e-9:
                best = cl
            for c in cl.clades:
                walk(c)
        walk(tree.root)
        if best is None:
            return None
        return frozenset(t.name for t in best.get_terminals())

    # ---------- empty / error states ----------

    def _draw_empty_hint(self):
        self.ax.clear()
        self.ax.set_axis_off()
        self.ax.text(0.5, 0.5, _t("tree_empty"), ha='center', va='center',
                     fontsize=12, color='#9AA0A6', transform=self.ax.transAxes)
        self.canvas.draw_idle()

    def _draw_error(self, e):
        self.ax.clear()
        self.ax.set_axis_off()
        self.ax.text(0.5, 0.5, _t("tree_error").format(e), ha='center',
                     va='center', color='red', fontsize=12,
                     transform=self.ax.transAxes)
        self.canvas.draw_idle()


# --- Kept for backward compatibility: modal dialog wrapping the widget ---
class TreeViewerDialog(QDialog):
    def __init__(self, tree_path, parent=None):
        super().__init__(parent)
        self.setWindowTitle(_t("tree_result").format(os.path.basename(tree_path)))
        self.setWindowIcon(QIcon(resource_path('icon.png')))
        self.resize(1200, 800)
        layout = QVBoxLayout(self)
        self.viewer = TreeViewerWidget()
        self.viewer.load_tree(tree_path)
        layout.addWidget(self.viewer)
