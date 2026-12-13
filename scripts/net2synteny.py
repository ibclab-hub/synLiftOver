#!/usr/bin/env python3
"""Convert a UCSC (syntenic) net file into a synLiftOver synteny BED.

Each fill line in the net becomes one synteny block:
  - reference span  = fill tStart .. tStart+tSize (gaps inside the fill are included,
                      as in any synteny block)
  - target span     = fill qStart .. qStart+qSize on qName, strand qStrand
Nested fills (fills inside gaps of a parent fill, e.g. inversions) become their own
blocks. Blocks are written deepest-first per chromosome, so that synLiftOver's
first-match assignment gives an AXT block the most specific fill that contains it.

Output columns (synLiftOver 9-column format + 2 informational columns):
  ID refChr refStart refEnd refStrand tarChr tarStart tarEnd tarStrand netType chainId

Coordinates:
  - start is 0-based, end is the 1-based closed end (= half-open BED), as in net files.
  - net files report qStart of '-' fills on the FORWARD target strand. AXT files use
    reverse-complement coordinates for '-' blocks. --minus-coords axt (default)
    converts '-' target spans to AXT convention (needs --target-sizes);
    --minus-coords forward keeps the net values.
"""
import argparse
import re
import sys

FILL = re.compile(r'^( *)fill (\d+) (\d+) (\S+) ([+-]) (\d+) (\d+) (.*)$')


def read_sizes(path):
    sizes = {}
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2:
                sizes[fields[0]] = int(fields[1])
    return sizes


def parse_net(path):
    """Yield (refChr, depth, tStart, tSize, qName, qStrand, qStart, qSize, type, chainId)."""
    ref_chr = None
    with open(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith('net '):
                ref_chr = line.split()[1]
                continue
            match = FILL.match(line.rstrip('\n'))
            if not match:
                continue  # gap lines and comments are not blocks
            if ref_chr is None:
                sys.exit(f'{path}:{number}: fill before any net line')
            indent, ts, tsize, qname, qstrand, qs, qsize, rest = match.groups()
            attrs = rest.split()
            info = dict(zip(attrs[0::2], attrs[1::2]))
            yield (ref_chr, len(indent), int(ts), int(tsize), qname, qstrand,
                   int(qs), int(qsize), info.get('type', 'NA'), info.get('id', 'NA'))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('net', help='net or syn.net file (uncompressed)')
    parser.add_argument('--target-sizes', help='target (query) chrom.sizes; required for --minus-coords axt')
    parser.add_argument('--minus-coords', choices=['axt', 'forward'], default='axt')
    parser.add_argument('--min-size', type=int, default=0,
                        help='drop blocks whose reference span is smaller than this (bp)')
    parser.add_argument('--types', default='top,syn,inv,nonSyn',
                        help='comma-separated net types to keep (default: all present)')
    parser.add_argument('--ref-strand', default='+')
    args = parser.parse_args()

    keep = set(args.types.split(','))
    sizes = read_sizes(args.target_sizes) if args.target_sizes else None
    if args.minus_coords == 'axt' and sizes is None:
        parser.error('--minus-coords axt needs --target-sizes')

    blocks, dropped = [], {'size': 0, 'type': 0}
    for order, (rchr, depth, ts, tsize, qname, qstrand, qs, qsize, ntype, cid) in enumerate(parse_net(args.net)):
        if ntype not in keep:
            dropped['type'] += 1
            continue
        if tsize < args.min_size:
            dropped['size'] += 1
            continue
        tar_start, tar_end = qs, qs + qsize
        if qstrand == '-' and args.minus_coords == 'axt':
            if qname not in sizes:
                sys.exit(f'target chromosome {qname} missing from {args.target_sizes}')
            tar_start, tar_end = sizes[qname] - (qs + qsize), sizes[qname] - qs
        blocks.append((rchr, depth, order, ts, ts + tsize, qname, tar_start, tar_end, qstrand, ntype, cid))

    # Deepest fill first within each reference chromosome; file order otherwise.
    chrom_order = {}
    for b in blocks:
        chrom_order.setdefault(b[0], len(chrom_order))
    blocks.sort(key=lambda b: (chrom_order[b[0]], -b[1], b[3], b[2]))

    out = sys.stdout
    for i, (rchr, depth, _, rs, re_, qname, qs, qe, qstrand, ntype, cid) in enumerate(blocks, 1):
        out.write(f'{i}\t{rchr}\t{rs}\t{re_}\t{args.ref_strand}\t{qname}\t{qs}\t{qe}\t{qstrand}\t{ntype}\t{cid}\n')

    counts = {}
    for b in blocks:
        counts[b[9]] = counts.get(b[9], 0) + 1
    print(f'blocks written: {len(blocks)} {counts}; dropped by type: {dropped["type"]}, '
          f'by --min-size: {dropped["size"]}', file=sys.stderr)


if __name__ == '__main__':
    main()
