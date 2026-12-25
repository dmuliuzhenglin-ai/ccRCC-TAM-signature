import gzip, csv, re, io, os

p = r'D:\KIRC_IJMS\data\raw\bulk\GSE167573\GSE167573_series_matrix.txt.gz'
acc = []
time = []
status = []
tissue = []
with gzip.open(p, 'rt', encoding='utf-8', errors='replace') as f:
    for line in f:
        if line.startswith('!Sample_geo_accession'):
            acc = [x.strip().strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1') and 'os time' in line:
            time = [x.split(':', 1)[1].strip().strip('"') if ':' in x else x.strip().strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1') and 'OS status' in line:
            status = [x.split(':', 1)[1].strip().strip('"') if ':' in x else x.strip().strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1') and 'tissue' in line:
            tissue = [x.split(':', 1)[1].strip().strip('"') if ':' in x else x.strip().strip('"') for x in line.split('\t')[1:]]

print('n acc', len(acc), 'time', len(time), 'status', len(status))

meta = list(csv.DictReader(open(r'D:\KIRC_IJMS\results\tables\bulk_gse167573_meta.csv', encoding='utf-8')))
gidx = {g: i for i, g in enumerate(acc)}
for m in meta:
    if m['sample'] in ('TFE3-64', 'TFE3-63', 'TFE3-47', 'TFE3-68', 'TFE3-48', 'TFE3-53', 'TFE3-59', 'TFE3-60'):
        i = gidx.get(m['geo'])
        if i is None:
            print(m['sample'], 'geo not in matrix', m['geo']); continue
        print(m['sample'], m['geo'], 'raw time=', time[i], 'raw status=', status[i], 'raw tissue=', tissue[i][:20])

# raw cohort accounting from matrix itself
n_tumor = sum(1 for t in tissue if t and 'normal' not in t.lower())
n_normal = sum(1 for t in tissue if t and 'normal' in t.lower())
print('raw tumor', n_tumor, 'raw normal', n_normal)
# outcome available tumor
avail = 0; ev = 0
for i, t in enumerate(tissue):
    if t and 'normal' not in t.lower():
        if status[i] not in ('NA', '') and time[i] not in ('NA', ''):
            avail += 1; ev += int(status[i])
print('tumor OS+time available', avail, 'events', ev)
avail2 = 0; ev2 = 0
for i, t in enumerate(tissue):
    if t and 'normal' not in t.lower():
        if status[i] not in ('NA', ''):
            avail2 += 1; ev2 += int(status[i])
print('tumor OS available', avail2, 'events', ev2)
