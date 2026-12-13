from artifact_tool import Blob, SpreadsheetFile
import csv, math, statistics, os

XLSX = '/mnt/data/phenotypes_teo_qtl_2021(6).xlsx'
GENO = '/mnt/data/genotypes_TEO_markerQC_SAFE_for_Rqtl2.csv'
PHENO_QTL = '/mnt/data/phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv'
OUT = '/mnt/data/phenotypes_TEO_herbivore_pressure_DERIVED_for_Rqtl2.csv'
QC = '/mnt/data/phenotypes_TEO_herbivore_pressure_DERIVED_QC_summary.csv'

# ---------- helpers ----------
def read_ids_from_csv(path):
    with open(path, newline='', encoding='utf-8-sig') as f:
        reader = csv.reader(f)
        header = next(reader)
        return header[0], [row[0].strip() for row in reader if row]

def to_id(x):
    if x is None or x == '':
        return None
    if isinstance(x, bool):
        return None
    if isinstance(x, int):
        return f'{x}_sorted'
    if isinstance(x, float):
        return f'{int(x)}_sorted' if x.is_integer() else f'{x}_sorted'
    s = str(x).strip()
    if not s:
        return None
    if s.endswith('_sorted'):
        return s
    try:
        xf = float(s)
        return f'{int(xf)}_sorted' if xf.is_integer() else f'{s}_sorted'
    except Exception:
        return f'{s}_sorted'

def num(x):
    if x is None or x == '':
        return None
    if isinstance(x, (int, float)) and not isinstance(x, bool):
        if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
            return None
        return float(x)
    try:
        y = float(str(x).strip())
        if math.isnan(y) or math.isinf(y):
            return None
        return y
    except Exception:
        return None

def log1p(x):
    x = num(x)
    if x is None:
        return None
    if x < -1:
        return None
    return math.log1p(x)

def safe_sum(vals):
    vals2 = [num(v) for v in vals]
    if any(v is None for v in vals2):
        return None
    return sum(vals2)

def fmt(v):
    if v is None:
        return ''
    if isinstance(v, str):
        return v
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v) or math.isinf(v):
            return ''
        # Stable precision without unnecessary trailing zeros
        return f'{v:.10g}'
    return str(v)

# ---------- read QTL IDs and verify order ----------
geno_id_col, geno_ids = read_ids_from_csv(GENO)
pheno_id_col, pheno_ids = read_ids_from_csv(PHENO_QTL)
if geno_id_col != 'genotypes_ids':
    raise ValueError(f'Unexpected genotype ID column: {geno_id_col}')
if pheno_id_col != 'genotypes_ids':
    raise ValueError(f'Unexpected phenotype QTL ID column: {pheno_id_col}')
if geno_ids != pheno_ids:
    raise ValueError('The genotype and QTL phenotype files do not have identical IDs in identical order.')
qtl_ids = geno_ids

# ---------- read herbivore phenotype Excel ----------
wb = SpreadsheetFile.import_xlsx(Blob.load(XLSX))
sheet = wb.worksheets.get_item('Sheet1')
# Known used range from inspection: A1:BA186
values = sheet.get_range('A1:BA186').values
headers = [str(h).strip() if h is not None else '' for h in values[0]]
rows = []
for row in values[1:]:
    # pad if needed
    row = list(row) + [None] * (len(headers) - len(row))
    if len(row) < len(headers):
        continue
    rec = dict(zip(headers, row[:len(headers)]))
    pid = to_id(rec.get('plant_ID'))
    if pid is not None:
        rec['genotypes_ids'] = pid
        rows.append(rec)
herb_by_id = {r['genotypes_ids']: r for r in rows}

# ---------- define variables ----------
count_cols_original = [
    'adult_ld_15','adult_ld_30','adult_ld_45','tot_adult_ld',
    'adult_ep_15','adult_ep_30','adult_ep_45','tot_adult_ep',
    'adult_ts_15','adult_ts_30','adult_ts_45','adult_ts_fruits','tot_adult_ts',
    'larva_ld_15','larva_ld_30','larva_ld_45','tot_larva_ld',
    'cluster_ld_15','cluster_ld_30','cluster_ld45','tot_cluster_ld'
]
# Normalized output names for problematic source names
renamed = {'cluster_ld45': 'cluster_ld_45'}

def out_name(col):
    return renamed.get(col, col)

session_components = {
    '15': ['adult_ld_15','adult_ep_15','adult_ts_15','larva_ld_15','cluster_ld_15'],
    '30': ['adult_ld_30','adult_ep_30','adult_ts_30','larva_ld_30','cluster_ld_30'],
    '45': ['adult_ld_45','adult_ep_45','adult_ts_45','larva_ld_45','cluster_ld45'],
}
adult_components = {
    '15': ['adult_ld_15','adult_ep_15','adult_ts_15'],
    '30': ['adult_ld_30','adult_ep_30','adult_ts_30'],
    '45': ['adult_ld_45','adult_ep_45','adult_ts_45'],
}
ld_components = {
    '15': ['adult_ld_15','larva_ld_15','cluster_ld_15'],
    '30': ['adult_ld_30','larva_ld_30','cluster_ld_30'],
    '45': ['adult_ld_45','larva_ld_45','cluster_ld45'],
}
total_components_reported = ['tot_adult_ld','tot_adult_ep','tot_adult_ts','tot_larva_ld','tot_cluster_ld']
total_adult_components = ['tot_adult_ld','tot_adult_ep','tot_adult_ts']
total_ld_components = ['tot_adult_ld','tot_larva_ld','tot_cluster_ld']

# ---------- first pass: derive non-zscore traits ----------
records = []
for gid in qtl_ids:
    src = herb_by_id.get(gid)
    out = {'genotypes_ids': gid}
    if src is None:
        # fill later all numeric columns as missing
        records.append(out)
        continue

    # log1p-transformed individual herbivore variables
    for c in count_cols_original:
        out[f'log1p_{out_name(c)}'] = log1p(src.get(c))

    # Keep larval category as numeric but do not use it in pressure indices
    out['tot_larva_ld_categories_numeric'] = num(src.get('tot_larva_ld_categories'))

    # Session counts
    for session, comps in session_components.items():
        total_count = safe_sum(src.get(c) for c in comps)
        out[f'herbivore_count_{session}'] = total_count
        out[f'log1p_herbivore_count_{session}'] = log1p(total_count)
        adult_count = safe_sum(src.get(c) for c in adult_components[session])
        out[f'adult_herbivore_count_{session}'] = adult_count
        out[f'log1p_adult_herbivore_count_{session}'] = log1p(adult_count)
        ld_count = safe_sum(src.get(c) for c in ld_components[session])
        out[f'ld_herbivore_count_{session}'] = ld_count
        out[f'log1p_ld_herbivore_count_{session}'] = log1p(ld_count)

    # Cumulative counts from session-level sums and reported total columns
    session_total = safe_sum(out.get(f'herbivore_count_{s}') for s in ['15','30','45'])
    reported_total = safe_sum(src.get(c) for c in total_components_reported)
    adult_total = safe_sum(src.get(c) for c in total_adult_components)
    ld_total = safe_sum(src.get(c) for c in total_ld_components)
    out['total_herbivore_count_sessions'] = session_total
    out['log1p_total_herbivore_count_sessions'] = log1p(session_total)
    out['total_herbivore_count_reported'] = reported_total
    out['log1p_total_herbivore_count_reported'] = log1p(reported_total)
    out['total_adult_herbivore_count'] = adult_total
    out['log1p_total_adult_herbivore_count'] = log1p(adult_total)
    out['total_ld_herbivore_count'] = ld_total
    out['log1p_total_ld_herbivore_count'] = log1p(ld_total)

    # Optional damage-per-herbivore traits aligned with the sampling sessions
    # dam3 and dam4 both use the 45-day herbivore pressure, as requested.
    for dam_col, denom_col, label in [
        ('dam1','herbivore_count_15','dam1_per_herbivore_15'),
        ('dam2','herbivore_count_30','dam2_per_herbivore_30'),
        ('dam3','herbivore_count_45','dam3_per_herbivore_45'),
        ('dam4','herbivore_count_45','dam4_per_herbivore_45'),
    ]:
        dam = num(src.get(dam_col))
        denom = num(out.get(denom_col))
        out[label] = None if dam is None or denom is None else dam / (denom + 1.0)
        out[f'log1p_{label}'] = log1p(out[label])

    records.append(out)

# ---------- z-score / pressure-index helpers ----------
def mean_sd_for_base_col(base_col):
    vals = [r.get(base_col) for r in records]
    vals = [v for v in vals if isinstance(v, (int, float)) and not math.isnan(v)]
    if len(vals) < 2:
        return None, None
    mean = sum(vals) / len(vals)
    sd = statistics.stdev(vals)
    if sd == 0 or math.isnan(sd):
        return mean, None
    return mean, sd

# zscore log1p individual components and derived count components
z_source_cols = []
for c in count_cols_original:
    z_source_cols.append(f'log1p_{out_name(c)}')
for s in ['15','30','45']:
    z_source_cols.extend([
        f'log1p_herbivore_count_{s}',
        f'log1p_adult_herbivore_count_{s}',
        f'log1p_ld_herbivore_count_{s}',
    ])
z_source_cols.extend([
    'log1p_total_herbivore_count_sessions',
    'log1p_total_herbivore_count_reported',
    'log1p_total_adult_herbivore_count',
    'log1p_total_ld_herbivore_count'
])

mean_sd = {c: mean_sd_for_base_col(c) for c in z_source_cols}
for r in records:
    for c in z_source_cols:
        v = r.get(c)
        mean, sd = mean_sd[c]
        r[f'z_{c}'] = None if v is None or sd is None else (v - mean) / sd

def zmean(r, component_cols):
    vals = []
    for c in component_cols:
        zcol = f'z_log1p_{out_name(c)}'
        v = r.get(zcol)
        if v is None:
            return None
        vals.append(v)
    return sum(vals) / len(vals)

def zmean_direct(r, log_cols):
    vals = []
    for c in log_cols:
        v = r.get(f'z_{c}')
        if v is None:
            return None
        vals.append(v)
    return sum(vals) / len(vals)

for r in records:
    for session in ['15','30','45']:
        r[f'herbivore_pressure_{session}_zmean'] = zmean(r, session_components[session])
        r[f'adult_herbivore_pressure_{session}_zmean'] = zmean(r, adult_components[session])
        r[f'ld_herbivore_pressure_{session}_zmean'] = zmean(r, ld_components[session])
    r['total_herbivore_pressure_reported_zmean'] = zmean(r, total_components_reported)
    r['total_adult_herbivore_pressure_zmean'] = zmean(r, total_adult_components)
    r['total_ld_herbivore_pressure_zmean'] = zmean(r, total_ld_components)
    r['overall_session_herbivore_pressure_zmean'] = zmean_direct(
        r,
        ['log1p_herbivore_count_15','log1p_herbivore_count_30','log1p_herbivore_count_45']
    )

# ---------- column order ----------
columns = ['genotypes_ids']
columns += [f'log1p_{out_name(c)}' for c in count_cols_original]
columns += ['tot_larva_ld_categories_numeric']
for session in ['15','30','45']:
    columns += [
        f'herbivore_count_{session}', f'log1p_herbivore_count_{session}', f'z_log1p_herbivore_count_{session}', f'herbivore_pressure_{session}_zmean',
        f'adult_herbivore_count_{session}', f'log1p_adult_herbivore_count_{session}', f'z_log1p_adult_herbivore_count_{session}', f'adult_herbivore_pressure_{session}_zmean',
        f'ld_herbivore_count_{session}', f'log1p_ld_herbivore_count_{session}', f'z_log1p_ld_herbivore_count_{session}', f'ld_herbivore_pressure_{session}_zmean',
    ]
columns += [
    'total_herbivore_count_sessions','log1p_total_herbivore_count_sessions','z_log1p_total_herbivore_count_sessions','overall_session_herbivore_pressure_zmean',
    'total_herbivore_count_reported','log1p_total_herbivore_count_reported','z_log1p_total_herbivore_count_reported','total_herbivore_pressure_reported_zmean',
    'total_adult_herbivore_count','log1p_total_adult_herbivore_count','z_log1p_total_adult_herbivore_count','total_adult_herbivore_pressure_zmean',
    'total_ld_herbivore_count','log1p_total_ld_herbivore_count','z_log1p_total_ld_herbivore_count','total_ld_herbivore_pressure_zmean',
]
columns += [
    'dam1_per_herbivore_15','log1p_dam1_per_herbivore_15',
    'dam2_per_herbivore_30','log1p_dam2_per_herbivore_30',
    'dam3_per_herbivore_45','log1p_dam3_per_herbivore_45',
    'dam4_per_herbivore_45','log1p_dam4_per_herbivore_45',
]
# ensure unique and present
seen=set(); columns_unique=[]
for c in columns:
    if c not in seen:
        columns_unique.append(c); seen.add(c)
columns=columns_unique

with open(OUT, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerow(columns)
    for r in records:
        writer.writerow([fmt(r.get(c)) for c in columns])

# ---------- QC summary ----------
qtl_set = set(qtl_ids)
herb_set = set(herb_by_id)
missing_from_herb = [gid for gid in qtl_ids if gid not in herb_set]
extra_herb = sorted(herb_set - qtl_set, key=lambda s: int(s.split('_')[0]) if s.split('_')[0].isdigit() else s)
summary_rows = []
summary_rows.append(['metric','value'])
summary_rows.append(['genotype_rows_in_QTL_input', len(geno_ids)])
summary_rows.append(['phenotype_rows_in_QTL_input', len(pheno_ids)])
summary_rows.append(['genotype_and_QTL_phenotype_IDs_identical_order', str(geno_ids == pheno_ids)])
summary_rows.append(['herbivore_rows_in_uploaded_excel', len(rows)])
summary_rows.append(['herbivore_IDs_matching_QTL_IDs', len(qtl_set & herb_set)])
summary_rows.append(['QTL_IDs_missing_in_herbivore_excel', len(missing_from_herb)])
summary_rows.append(['QTL_IDs_missing_list', ';'.join(missing_from_herb)])
summary_rows.append(['extra_herbivore_IDs_not_used_for_QTL', len(extra_herb)])
summary_rows.append(['extra_herbivore_IDs_not_used_list', ';'.join(extra_herb)])
summary_rows.append(['output_rows', len(records)])
summary_rows.append(['output_columns', len(columns)])
summary_rows.append(['ID_order_in_output_matches_genotype_file', str([r['genotypes_ids'] for r in records] == geno_ids)])
summary_rows.append(['note', 'Output preserves all 163 QTL mapping IDs in genotype/phenotype order; IDs absent from the herbivore Excel have blank phenotype values.'])

# trait missingness rows
summary_rows.append([])
summary_rows.append(['trait','n_non_missing','n_missing'])
for c in columns[1:]:
    n_non = sum(1 for r in records if r.get(c) is not None)
    summary_rows.append([c, n_non, len(records)-n_non])

with open(QC, 'w', newline='', encoding='utf-8') as f:
    writer = csv.writer(f)
    writer.writerows(summary_rows)

print('Wrote:', OUT)
print('Wrote:', QC)
print('Rows:', len(records), 'Columns:', len(columns))
print('Missing QTL IDs in herbivore Excel:', missing_from_herb)
print('Output ID order matches genotype:', [r['genotypes_ids'] for r in records] == geno_ids)
