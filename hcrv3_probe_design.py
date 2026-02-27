#!/usr/bin/env python3
"""
HCR v3 Probe Design Pipeline
Generates HCR v3 FISH probes for a given transcript ID and barcode.

Usage:
    python hcrv3_probe_design.py --txpt_id <ID> --fasta <file> --barcode <B1-B17>
    python hcrv3_probe_design.py --txpt_id <ID> --fasta <file> --barcode <B1-B17> [--exclude_fiveprime N] [--exclude_threeprime N]
"""

import argparse
import polars as pl
import numpy as np
import re
from collections import defaultdict
import subprocess
import xml.etree.ElementTree as ET
import json
import os

from Bio import Seq, SeqIO
from Bio.SeqUtils import MeltingTemp as mt
import primer3


# ── Core functions ─────────────────────────────────────────────────────────────

def get_cds(txpt_id, fasta):
    count = 0
    for record in SeqIO.parse(fasta, 'fasta'):
        if record.id == txpt_id:
            count += 1
            seq = record.seq
    if count == 0:
        raise ValueError(f'Transcript ID {txpt_id} not found.')
    elif count > 1:
        raise ValueError(f'Transcript ID {txpt_id} not unique. {count} entries found.')
    else:
        return seq


def find_homopolymer(seq, max_len=4):
    return bool(re.search(r'(.)\1{' + str(max_len - 1) + r',}', str(seq)))


def tm_diff(seqA, seqB, max_diff=5):
    tmA = mt.Tm_NN(seqA, nn_table=mt.R_DNA_NN1)
    tmB = mt.Tm_NN(seqB, nn_table=mt.R_DNA_NN1)
    return np.abs(tmA - tmB) <= max_diff


def find_hairpins(seqA, seqB, max_gibbs=-2000):
    hpA = primer3.bindings.calc_hairpin(seqA).dg > max_gibbs
    hpB = primer3.bindings.calc_hairpin(seqB).dg > max_gibbs
    return all([hpA, hpB])


def blast_fasta(query, subject, evalue=1, out="results.xml"):
    subprocess.run([
        "blastn",
        "-task", "blastn-short",
        "-query", query,
        "-subject", subject,
        "-evalue", str(evalue),
        "-outfmt", "5",
        "-num_alignments", "10",
        "-max_hsps", "5",
        "-out", out
    ], check=True)

    tree = ET.parse(out)
    root = tree.getroot()

    stats = defaultdict(list)
    for iteration in root.iter("Iteration"):
        query_name = iteration.find("Iteration_query-def").text
        for hit in iteration.iter("Hit"):
            subject_name = hit.find("Hit_def").text
            for hsp in hit.iter("Hsp"):
                identity = int(hsp.find("Hsp_identity").text)
                align_len = int(hsp.find("Hsp_align-len").text)
                pct_identity = (identity / align_len) * 100
                stats[query_name].append((subject_name, pct_identity))

    return stats


def filter_by_interval(probe_list, interval=52):
    kept = []
    for item in probe_list:
        idx = item[0]
        if not any(abs(idx - k[0]) <= interval for k in kept):
            kept.append(item)
    return kept


def make_all_probes(seq, fasta, exclude_fiveprime=None, exclude_threeprime=None):
    revcomp = seq.reverse_complement()

    if exclude_fiveprime:
        revcomp = revcomp[exclude_fiveprime:]
    if exclude_threeprime:
        revcomp = revcomp[:-exclude_threeprime]

    # Make candidates
    candidates = [(i, revcomp[i:i + 52]) for i in range(len(revcomp) - 52)]

    # Remove homopolymers >= 4bp
    candidates = [i for i in candidates if not find_homopolymer(i[1])]

    # Split into pairs
    candidates = [(i[0], i[1][:25], i[1][-25:]) for i in candidates]

    # Filter for large Tm differences
    candidates = [i for i in candidates if tm_diff(*i[1:])]

    # Filter for secondary structure
    candidates = [i for i in candidates if find_hairpins(*i[1:])]

    # Write temporary fasta
    with open('temp.fa', 'w') as f:
        for i, v in enumerate(candidates):
            for j, w in enumerate(v[1:]):
                f.writelines(f'>{i}_{j}\n{str(w)}\n')

    # Run BLAST search
    stats = blast_fasta('temp.fa', fasta)
    os.remove('temp.fa')

    blast_pass = []
    for k, v in stats.items():
        if len(v) == 1:
            blast_pass.append(k)
        else:
            pct_match = [i[1] < 60 for i in v[1:]]
            if all(pct_match):
                blast_pass.append(k)

    matched = defaultdict(list)
    for i in blast_pass:
        k, v = i.split('_')
        matched[k].append(v)

    passed = []
    for k, v in matched.items():
        if len(v) == 2:
            passed.append(int(k))

    candidates = [v for i, v in enumerate(candidates) if i in passed]

    # For overlaps, pick first
    final = filter_by_interval(candidates)

    return final


def add_amplifiers(probe_list, barcode, txpt_id, json_file='HCRv3_initiators.json'):
    with open(json_file, 'r') as f:
        init_dict = json.load(f)

    init_dict = init_dict[barcode]

    outprobes = []
    for p in probe_list:
        first = f"{init_dict['up']}{init_dict['upspc']}{str(p[1])}"
        second = f"{str(p[2])}{init_dict['dnspc']}{init_dict['dn']}"
        outprobes.append((first, second))

    out_dict = defaultdict(list)
    for i, v in enumerate(outprobes):
        out_dict['Name'].append(f'{txpt_id}_{i}')
        out_dict['Sequence 1'].append(v[0])
        out_dict['Sequence 2'].append(v[1])

    return pl.DataFrame(out_dict)


def generate_probes(txpt_id, fasta, barcode,
                    exclude_fiveprime=None, exclude_threeprime=None,
                    json_file='HCRv3_initiators.json'):
    seq = get_cds(txpt_id, fasta)

    candidates = make_all_probes(seq, fasta,
                                 exclude_fiveprime=exclude_fiveprime,
                                 exclude_threeprime=exclude_threeprime)

    final = add_amplifiers(candidates, barcode, txpt_id, json_file=json_file)

    out_file = f'{txpt_id}_hcrv3Probes.xlsx'
    final.write_excel(out_file)
    print(f"Done — {len(final)} probes written to {out_file}")
    return final


# ── CLI ────────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(description='Design HCR v3 FISH probes.')
    parser.add_argument('--txpt_id',           required=True,  help='Transcript ID to target')
    parser.add_argument('--fasta',             required=True,  help='Path to CDS FASTA file')
    parser.add_argument('--barcode',           required=True,  help='HCR barcode (e.g. B1, B5)')
    parser.add_argument('--exclude_fiveprime', type=int, default=None, help="Bases to exclude from 5' end")
    parser.add_argument('--exclude_threeprime',type=int, default=None, help="Bases to exclude from 3' end")
    parser.add_argument('--json_file',         default='HCRv3_initiators.json', help='Path to initiator JSON file')
    return parser.parse_args()


if __name__ == '__main__':
    args = parse_args()
    generate_probes(
        txpt_id=args.txpt_id,
        fasta=args.fasta,
        barcode=args.barcode,
        exclude_fiveprime=args.exclude_fiveprime,
        exclude_threeprime=args.exclude_threeprime,
        json_file=args.json_file
    )
