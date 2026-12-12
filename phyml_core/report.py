"""CSV/XLSX run summary (Qt-free)."""
import csv
import math
import tempfile
import os
from typing import List

from .i18n import _t
from .runner import FileResult

SUMMARY_COLUMNS = ('file', 'status', 'model', 'taxa', 'lnL', 'gamma', 'tstv', 'time', 'tree')
_STATUS_TEXT = {'ok': 'OK', 'fail': 'FAIL', 'cancelled': 'CANCELLED'}
_XLSX_WIDTHS = (28, 8, 16, 8, 12, 10, 10, 12)
MODEL_KEYS = ('model', 'lnL', 'BIC', 'dBIC', 'wBIC', 'AIC', 'dAIC', 'wAIC', 'AICc', 'dAICc', 'wAICc')
CSV_NAME = 'phymlgui_summary.csv'
XLSX_NAME = 'phymlgui_summary.xlsx'


def summary_rows(files: List[FileResult]) -> List[dict]:
    rows = []
    for f in files:
        row = {c: (f.stats or {}).get(c) or '' for c in SUMMARY_COLUMNS}
        row['file'] = os.path.basename(f.file)
        row['status'] = _STATUS_TEXT.get(f.status, str(f.status).upper())
        row['tree'] = f.tree or ''
        rows.append(row)
    return rows


def write_summary(rows: List[dict], out_dir: str, *, files=(), history=()) -> List[str]:
    """Write the CSV (and the XLSX if openpyxl is installed); return the written paths.

    OSError is propagated to the caller.
    """
    if any(os.path.lexists(os.path.join(out_dir, name)) for name in (CSV_NAME, XLSX_NAME)):
        out_dir = tempfile.mkdtemp(prefix='phymlgui-report-', dir=out_dir)
    csv_path = os.path.join(out_dir, CSV_NAME)
    with open(csv_path, 'x', newline='', encoding='utf-8-sig') as f:
        wr = csv.DictWriter(f, fieldnames=SUMMARY_COLUMNS, delimiter=';', extrasaction='ignore')
        wr.writeheader()
        wr.writerows(rows)
    written = [csv_path]
    try:
        from openpyxl import Workbook
    except ImportError:
        return written
    cols = SUMMARY_COLUMNS[:-1]
    wb = Workbook()
    ws = wb.active
    ws.title = 'Summary'
    ws.append([_t('sum_col_' + c.lower()) for c in cols])
    for r in rows:
        ws.append([r.get(c) or '' for c in cols])
    for col, width in zip('ABCDEFGHI', _XLSX_WIDTHS):
        ws.column_dimensions[col].width = width
    stats = wb.create_sheet('Statistics')
    keys = ('model', 'taxa', 'lnL', 'k', 'AIC', 'AICc', 'BIC', 'time')
    stats.append(['File', *keys, 'Tree', 'Error'])
    models = wb.create_sheet('ModelFinder')
    from openpyxl.chart import BarChart, Reference
    from openpyxl.styles import PatternFill, Font
    from openpyxl.formatting.rule import CellIsRule
    models.append(['File', *[_t('sum_col_' + key) for key in MODEL_KEYS]])
    charts = None
    plot_count = 0
    for f in files:
        stats.append([f.file, *(f.stats.get(k) for k in keys), f.tree, f.error])
        start = models.max_row + 1
        for model in f.stats.get('models', []):
            models.append([f.file, *(model.get(k) for k in MODEL_KEYS)])
        if models.max_row >= start:
            best = PatternFill('solid', fgColor='AFE6C9')
            for col in ('E', 'H', 'K'):
                models.conditional_formatting.add(f'{col}{start}:{col}{models.max_row}',
                    CellIsRule(operator='equal', formula=['0'], fill=best))
            if charts is None:
                charts = wb.create_sheet('Charts')
            chart = BarChart()
            chart.type = 'bar'
            chart.title = os.path.basename(f.file) + ' • ΔBIC'
            chart.legend = None
            chart.width = 22
            end = min(start + 9, models.max_row)
            chart.add_data(Reference(models, min_col=5, min_row=start, max_row=end))
            chart.set_categories(Reference(models, min_col=2, min_row=start, max_row=end))
            charts.add_chart(chart, 'A' + str(1 + 16 * plot_count))
            plot_count += 1
    runs = wb.create_sheet('History')
    runs.append(['Date', 'Project', 'File', 'Engine', 'Status', *keys])
    for row in history:
        runs.append([row.get(k) for k in ('ts', 'project', 'file', 'engine', 'status', *keys)])
    for sheet in wb:
        if sheet is charts:
            continue
        for cell in sheet[1]:
            cell.font = Font(color='FFFFFF', bold=True)
            cell.fill = PatternFill('solid', fgColor='20576B')
        sheet.freeze_panes = 'A2'
        sheet.auto_filter.ref = sheet.dimensions
        for column in sheet.columns:
            if sheet != ws:
                sheet.column_dimensions[column[0].column_letter].width = min(60, max(14, max(len(str(cell.value)) for cell in column) + 2))
            for cell in column[1:]:
                if cell.data_type == 'f':
                    cell.data_type = 's'
                if (sheet is models and cell.column > 2 or
                        column[0].value in ('lnL', 'k', 'AIC', 'AICc', 'BIC', 'taxa')) and cell.value:
                    try:
                        value = float(cell.value)
                        if math.isfinite(value):
                            cell.value = value
                    except (ValueError, TypeError):
                        pass
    xlsx_path = os.path.join(out_dir, XLSX_NAME)
    wb.save(xlsx_path)
    written.append(xlsx_path)
    return written
