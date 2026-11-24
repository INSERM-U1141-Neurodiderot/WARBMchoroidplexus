#!/usr/bin/env python3
"""
apply_coding_mutation_v2.py

Version robuste pour appliquer une mutation codante (ex: c.68G>A) sur tous
les transcripts "*_PA" du gène ENSG00000115839 en se basant sur le GTF +
le FASTA transcriptomique (spliced transcripts).

Fonctionnalités robustes :
 - Parse complet du GTF (CDS + exons) pour reconstruire le mapping
   génomique <-> position transcript (spliced) en tenant compte du brin.
 - Supporte transcripts sur brin + et -.
 - Gère CDS fragmentés, CDS absent (log & skip), transcripts trop courts.
 - Vérifie que la base ciblée dans le CDS est bien la base attendue (G) et
   affiche un avertissement si non ; remplace néanmoins par la base cible (A)
   à la position c.N.
 - Écrit un FASTA de sortie avec toutes les séquences (mutées ou non) et
   génère un rapport résumé (TSV) listant ce qui a été fait.

Usage:
    python3 apply_coding_mutation_v2.py --gtf annotation.gtf \
        --fasta transcriptome.fa \
        --gene ENSG00000115839 \
        --suffix _PA \
        --cpos 68 \
        --from G --to A \
        --outfa transcriptome_mutated.fa \
        --report mutation_report.tsv

Dépendances : Biopython (`pip install biopython`).

Limitation :
 - On suppose que le FASTA du transcriptome contient des séquences splicées
   correspondant exactement aux transcript_id présents dans le GTF (ici
   on recherche les transcript_id qui se terminent par le suffix donné).

"""

import sys
import argparse
import re
from collections import defaultdict, OrderedDict
from Bio import SeqIO

attr_re = re.compile(r"\s*([^\s]+)\s+\"([^\"]*)\";")


def parse_attributes(attrstring):
    d = OrderedDict()
    for m in attr_re.finditer(attrstring):
        d[m.group(1)] = m.group(2)
    return d


def fmt_attributes(d):
    return ' '.join(f'{k} "{v}";' for k, v in d.items())


def read_gtf(gtf_path):
    """Retourne dicts: transcripts -> list(entries), and mapping transcript->gene"""
    transcripts = defaultdict(list)
    transcript_to_gene = {}
    with open(gtf_path) as fh:
        for ln in fh:
            if ln.startswith('#') or not ln.strip():
                continue
            cols = ln.rstrip('\n').split('\t')
            if len(cols) < 9:
                continue
            seqname, source, feature, start, end, score, strand, frame, attrs = cols[:9]
            at = parse_attributes(attrs)
            tid = at.get('transcript_id')
            gid = at.get('gene_id')
            entry = {
                'seqname': seqname,
                'source': source,
                'feature': feature,
                'start': int(start),
                'end': int(end),
                'score': score,
                'strand': strand,
                'frame': frame,
                'attrs': at,
                'raw': ln.rstrip('\n')
            }
            if tid:
                transcripts[tid].append(entry)
                if gid:
                    transcript_to_gene[tid] = gid
    return transcripts, transcript_to_gene


def build_exon_transcript_map(entries):
    """Construit mapping genomic_pos -> transcript_pos (1-indexed) pour les exons.
    Retourne mapping dict, total_transcript_length, strand.
    entries: list d'entries GTF pour un transcript
    """
    exon_entries = [e for e in entries if e['feature'] == 'exon']
    if not exon_entries:
        return {}, 0, None
    strand = exon_entries[0]['strand']
    # trier exons dans l'ordre transcript (5' -> 3')
    if strand == '+':
        exon_entries.sort(key=lambda x: x['start'])
    else:
        exon_entries.sort(key=lambda x: x['start'], reverse=True)

    mapping = {}  # genomic_pos -> transcript_pos
    tpos = 1
    exon_intervals = []  # list of (start,end, transcript_start, transcript_end)
    for ex in exon_entries:
        s = ex['start']
        e = ex['end']
        if s > e:
            s, e = e, s
        exon_intervals.append((s, e, tpos, tpos + (e - s)))
        for gpos in range(s, e + 1):
            mapping[gpos] = tpos
            tpos += 1
    return mapping, tpos - 1, strand


def collect_cds_positions(entries, strand):
    cds_entries = [e for e in entries if e['feature'] == 'CDS']
    if not cds_entries:
        return []
    # For determining transcript order of CDS, sort by start ascending for +,
    # descending for - (we will later map genomic_pos -> transcript_pos)
    if strand == '+':
        cds_entries.sort(key=lambda x: x['start'])
    else:
        cds_entries.sort(key=lambda x: x['start'], reverse=True)
    positions = []
    for c in cds_entries:
        s = c['start']
        e = c['end']
        if s > e:
            s, e = e, s
        # iterate in genomic coord order (increasing) but mapping to transcript pos will
        # provide correct transcript order thanks to how mapping was built
        for g in range(s, e + 1):
            positions.append(g)
    return positions


def main():
    p = argparse.ArgumentParser(description='Apply coding mutation c.Nx>y using GTF+FASTA')
    p.add_argument('--gtf', required=True)
    p.add_argument('--fasta', required=True)
    p.add_argument('--gene', required=True)
    p.add_argument('--suffix', default='_PA')
    p.add_argument('--cpos', type=int, required=True, help='position c.N (1-indexed) in CDS')
    p.add_argument('--from', dest='from_base', required=True)
    p.add_argument('--to', dest='to_base', required=True)
    p.add_argument('--outfa', required=True)
    p.add_argument('--report', required=True)
    args = p.parse_args()

    transcripts, transcript_to_gene = read_gtf(args.gtf)

    # index fasta records
    fasta_index = {rec.id.split()[0]: rec for rec in SeqIO.parse(args.fasta, 'fasta')}

    report_lines = ["transcript_id\tgene_id\tstatus\tinfo"]
    out_records = []

    for tid, entries in transcripts.items():
        gid = transcript_to_gene.get(tid)
        if gid != args.gene:
            continue
        if not tid.endswith(args.suffix):
            continue

        # Build exon mapping
        mapping, tlen, strand = build_exon_transcript_map(entries)
        if tlen == 0 or strand is None:
            report_lines.append(f"{tid}\t{gid}\tSKIP_NO_EXONS\tno exons found")
            continue

        # Collect CDS genomic positions in transcript order
        cds_genomic_positions = collect_cds_positions(entries, strand)
        if not cds_genomic_positions:
            report_lines.append(f"{tid}\t{gid}\tSKIP_NO_CDS\tno CDS features")
            continue

        # Map CDS genomic positions to transcript positions via mapping and preserve order by transcript pos
        cds_tpos = []  # list of transcript positions (1-indexed) in CDS order
        cds_tpos_genomic = []  # tuples (tpos, genomic)
        for g in cds_genomic_positions:
            if g in mapping:
                cds_tpos_genomic.append((mapping[g], g))
            else:
                # This can happen if CDS overlaps intron; we warn and skip such genomic pos
                pass
        # Sort by transcript position to ensure correct CDS concatenation order
        cds_tpos_genomic.sort(key=lambda x: x[0])
        cds_tpos = [tp for tp, g in cds_tpos_genomic]
        cds_genomic_ordered = [g for tp, g in cds_tpos_genomic]

        if len(cds_tpos) < args.cpos:
            report_lines.append(f"{tid}\t{gid}\tSKIP_CDS_TOO_SHORT\tCDS_length={len(cds_tpos)}<c{args.cpos}")
            continue

        # Determine target genomic and transcript position for c.N
        target_index = args.cpos - 1
        target_genomic = cds_genomic_ordered[target_index]
        target_transcript_pos = cds_tpos[target_index]

        # Find FASTA record for transcript
        rec = fasta_index.get(tid)
        if rec is None:
            report_lines.append(f"{tid}\t{gid}\tSKIP_NO_FASTA\ttranscript not found in FASTA")
            continue

        seq = str(rec.seq)
        if len(seq) < target_transcript_pos:
            report_lines.append(f"{tid}\t{gid}\tSKIP_FASTA_TOO_SHORT\tfasta_len={len(seq)}<tpos{target_transcript_pos}")
            continue

        old_base = seq[target_transcript_pos - 1]
        if old_base.upper() != args.from_base.upper():
            info = f"WARN_BASE_MISMATCH: pos{target_transcript_pos}={old_base}, expected {args.from_base}"
            # We'll still perform substitution
        else:
            info = f"OK_BASE_MATCH: pos{target_transcript_pos}={old_base}"

        # Perform substitution (preserve case of original base if possible)
        new_base = args.to_base.upper()
        if old_base.islower():
            new_base = new_base.lower()
        seq_list = list(seq)
        seq_list[target_transcript_pos - 1] = new_base
        new_seq = ''.join(seq_list)

        # Create new record (replace sequence)
        new_rec = rec
        new_rec.seq = new_rec.seq.__class__(new_seq)
        out_records.append(new_rec)

        report_lines.append(f"{tid}\t{gid}\tMUTATED\tgenomic={target_genomic};tpos={target_transcript_pos};{info}")

    # For all fasta records not modified, append original sequences to output
    modified_ids = set(r.id.split()[0] for r in out_records)
    for rid, rec in fasta_index.items():
        if rid in modified_ids:
            continue
        out_records.append(rec)

    # Write output FASTA and report
    SeqIO.write(out_records, args.outfa, 'fasta')
    with open(args.report, 'w') as fh:
        fh.write('\n'.join(report_lines) + '\n')

    print('Done. Wrote mutated FASTA:', args.outfa)
    print('Report:', args.report)


if __name__ == '__main__':
    main()
