#!/usr/bin/env python3
"""
duplicate_transcripts_ENSG00000115839.py

Pour chaque transcript du gene ENSG00000115839 dans un GTF en entrée,
le script duplique le transcript en deux versions:
 - suffixe _PA : copie exacte (tous les features) avec transcript_id modifié
 - suffixe _MA : même transcript_id modifié, mais les exons 12..17 (inclus)
   sont supprimés si présents. Les autres features (CDS, UTR, etc.) qui
   **se chevauchent** avec les exons supprimés sont aussi retirés.

Usage:
    python3 duplicate_transcripts_ENSG00000115839.py input.gtf output.gtf

Notes:
 - Le script ajoute les nouvelles entrées à la fin du fichier de sortie
   (le reste du fichier est gardé intact).
 - Pour les transcripts MA, les exon_number sont renumérotés à partir de 1
   pour les exons conservés. Si le transcript a <12 exons, la version MA
   sera identique à la PA (sauf le suffixe _MA).
 - Sauvegarde toujours ton GTF original avant exécution.
"""

import sys
import re
from collections import defaultdict

TARGET_GENE = "ENSG00000115839"
PA_SUFFIX = "_PA"
MA_SUFFIX = "_MA"
REMOVE_START = 12
REMOVE_END = 17

attr_kv_re = re.compile(r'\s*([^\s]+)\s+"([^"]*)";')


def parse_attributes(attr_str):
    """Retourne un dict des attributs et garde l'ordre approximatif via list"""
    d = {}
    for m in attr_kv_re.finditer(attr_str):
        k = m.group(1)
        v = m.group(2)
        d[k] = v
    return d


def fmt_attributes(d):
    # Construit la chaîne d'attributs en conservant l'ordre des clés courantes
    parts = [f'{k} "{v}";' for k, v in d.items()]
    return " ".join(parts)


def overlaps(intervals, a, b):
    for (x, y) in intervals:
        if not (b < x or a > y):
            return True
    return False


if len(sys.argv) != 3:
    print("Usage: python3 duplicate_transcripts_ENSG00000115839.py input.gtf output.gtf", file=sys.stderr)
    sys.exit(1)

inpath = sys.argv[1]
outpath = sys.argv[2]

# Lire toutes les lignes et parser
lines = []
transcripts = defaultdict(list)  # transcript_id -> list of parsed entries
transcript_gene = {}  # transcript_id -> gene_id
other_lines = []  # header/comments and lines not belonging to target gene

with open(inpath, 'r') as f:
    for raw in f:
        line = raw.rstrip('\n')
        lines.append(line)

# Parse and separate
for line in lines:
    if line.startswith('#') or not line.strip():
        other_lines.append(line)
        continue
    cols = line.split('\t')
    if len(cols) < 9:
        other_lines.append(line)
        continue
    seqname, source, feature, start, end, score, strand, frame, attr = cols[:9]
    attrs = parse_attributes(attr)
    gene_id = attrs.get('gene_id')
    transcript_id = attrs.get('transcript_id')
    entry = {
        'line': line,
        'cols': cols,
        'seqname': seqname,
        'source': source,
        'feature': feature,
        'start': int(start),
        'end': int(end),
        'score': score,
        'strand': strand,
        'frame': frame,
        'attr_raw': attr,
        'attrs': attrs,
    }
    if gene_id == TARGET_GENE and transcript_id:
        transcripts[transcript_id].append(entry)
        transcript_gene[transcript_id] = gene_id
    else:
        other_lines.append(line)

# Préparer listes d'ajouts
added_lines = []

for tx_id, entries in transcripts.items():
    # Trier les entries par start coord (pour exon ordering) ; si même start, par end
    # On conserve l order d'origine stable-sort
    entries_sorted = sorted(entries, key=lambda e: (e['start'], e['end']))

    # Construire PA: copie exacte avec transcript_id modifié
    for e in entries_sorted:
        new_cols = list(e['cols'])
        # modifier transcript_id dans la colonne 9 (attributes)
        attrs = dict(e['attrs'])
        attrs['transcript_id'] = tx_id + PA_SUFFIX
        new_cols[8] = fmt_attributes(attrs)
        added_lines.append('\t'.join(new_cols))

    # Construire MA: supprimer exons 12..17 si présents
    # Identifier exons et leur ordre
    exon_entries = [e for e in entries_sorted if e['feature'] == 'exon']
    # Determine which exon indices to remove (1-based)
    remove_indices = set(range(REMOVE_START, REMOVE_END + 1))

    removed_intervals = []
    kept_exons = []
    for idx, ex in enumerate(exon_entries, start=1):
        if idx in remove_indices:
            removed_intervals.append((ex['start'], ex['end']))
        else:
            kept_exons.append(ex)

    # If no exons removed (i.e., transcript had <12 exons), MA will be identical to PA
    if not removed_intervals:
        for e in entries_sorted:
            new_cols = list(e['cols'])
            attrs = dict(e['attrs'])
            attrs['transcript_id'] = tx_id + MA_SUFFIX
            new_cols[8] = fmt_attributes(attrs)
            added_lines.append('\t'.join(new_cols))
        continue

    # Pour MA: on inclut uniquement les features qui NE se chevauchent PAS avec removed_intervals
    # Pour les exons conservés, on renumérote exon_number en séquentiel (1...)
    # Construire a map des exon original entries kept -> new exon_number
    new_exon_number = 1
    kept_exon_intervals = []
    kept_exon_ids = set()
    for ex in kept_exons:
        kept_exon_intervals.append((ex['start'], ex['end']))
        kept_exon_ids.add((ex['start'], ex['end']))

    # Itérer sur tous les entries; inclure si not overlaps removed_intervals
    for e in entries_sorted:
        if overlaps(removed_intervals, e['start'], e['end']):
            # on supprime cet entry car il chevauche un exon supprimé
            continue
        new_cols = list(e['cols'])
        attrs = dict(e['attrs'])
        # changer transcript_id
        attrs['transcript_id'] = tx_id + MA_SUFFIX
        # si c'est un exon, renuméroter exon_number
        if e['feature'] == 'exon':
            attrs['exon_number'] = str(new_exon_number)
            new_exon_number += 1
        # reconstruire attributs
        new_cols[8] = fmt_attributes(attrs)
        added_lines.append('\t'.join(new_cols))

# Écrire le fichier de sortie: d'abord les lignes non-ciblées, puis les blocs ajoutés
with open(outpath, 'w') as fo:
    for l in other_lines:
        fo.write(l + '\n')
    # séparer par commentaire pour visibilité
    fo.write('# --- Transcripts dupliqués pour gene ' + TARGET_GENE + '\n')
    for l in added_lines:
        fo.write(l + '\n')

print(f"Fini. Fichier écrit: {outpath}")
print(f"Transcripts dupliqués pour gene {TARGET_GENE} (suffixes {PA_SUFFIX} et {MA_SUFFIX}).")
