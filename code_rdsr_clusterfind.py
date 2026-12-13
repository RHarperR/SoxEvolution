"""Find rDsr clusters using (A AND B) OR ((A OR B) AND (E OR F OR H))."""
import argparse
from collections import defaultdict, Counter
from pathlib import Path


def cluster(indices, gap):
    groups = []
    for index in sorted(indices):
        if not groups or index - groups[-1][-1] > gap:
            groups.append([])
        groups[-1].append(index)
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('infile', type=Path, help='Two columns: protein ID and gene annotation')
    parser.add_argument('--outdir', type=Path, help='Default: input directory')
    parser.add_argument('--gap', type=int, default=10, help='Maximum difference between consecutive hit gene indices (default: 10)')
    args = parser.parse_args()
    if args.gap < 0:
        parser.error('--gap must be nonnegative')
    outdir = args.outdir or args.infile.parent
    outdir.mkdir(parents=True, exist_ok=True)
    # Keep the original filenames and five-column per-gene output format.
    stem = args.infile.stem
    if stem.startswith('00_'):
        stem = '01_' + stem[3:]
    prefix = outdir / stem
    groups = defaultdict(lambda: defaultdict(set))
    subjects = {}
    with args.infile.open(encoding='utf-8-sig') as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                subject, gene = line.strip().split('\t')
                genome, locus = subject.split('___')
                contig, index = locus.rsplit('_', 1)
                index = int(index)
            except ValueError as exc:
                raise ValueError(f'Invalid input at line {number}: {line.strip()}') from exc
            groups[genome, contig][index].add(gene)
            subjects[genome, contig, index] = subject
    all_genomes = {genome for genome, _ in groups}
    retained = defaultdict(list)
    counts = Counter()
    with Path(str(prefix) + '.operon.all.txt').open('w', encoding='utf-8') as output, \
         Path(str(prefix) + '.criteria.tsv').open('w', encoding='utf-8') as criteria:
        criteria.write('cluster_id\tgenome\tcontig\thas_A_and_B\thas_AB_member_and_EFH_member\tgenes\n')
        for (genome, contig), positions in groups.items():
            for indices in cluster(positions, args.gap):
                genes = set().union(*(positions[i] for i in indices))
                condition1 = {'dsrA', 'dsrB'} <= genes
                condition2 = bool(genes & {'dsrA', 'dsrB'}) and bool(genes & {'dsrE', 'dsrF', 'dsrH'})
                if not (condition1 or condition2):
                    continue
                counts['total'] += 1
                counts['condition1'] += condition1
                counts['condition2'] += condition2
                counts['intersection'] += condition1 and condition2
                cid = counts['total']
                retained[genome].append((cid, sorted(genes)))
                criteria.write(f'{cid}\t{genome}\t{contig}\t{int(condition1)}\t{int(condition2)}\t{",".join(sorted(genes))}\n')
                for index in indices:
                    subject = subjects[genome, contig, index]
                    locus = subject.split('___')[1]
                    output.write(f'{cid}\t{genome.removesuffix("_protein.faa")}\t{locus}\t{subject}\t{",".join(sorted(positions[index]))}\n')
    # Preserve the original second result filename as an identical copy of all retained clusters.
    Path(str(prefix) + '.operon.rdsrAB_dsrEFH.txt').write_bytes(Path(str(prefix) + '.operon.all.txt').read_bytes())
    Path(str(prefix) + '.operon.without.txt').write_text(''.join(g + '\n' for g in sorted(all_genomes - retained.keys())), encoding='utf-8')
    with Path(str(prefix) + '.multiple_clusters.txt').open('w', encoding='utf-8') as output:
        for genome, clusters in retained.items():
            if len(clusters) > 1:
                compositions = ' | '.join(f'{cid}: {", ".join(genes)}' for cid, genes in clusters)
                output.write(f'{genome.removesuffix("_protein.faa")}\t{compositions}\n')
    summary = (
        f'Gap: {args.gap}\n'
        f'Total clusters: {counts["total"]}\n'
        f'Condition 1 (A AND B): {counts["condition1"]}\n'
        f'Condition 2 ((A OR B) AND (E OR F OR H)): {counts["condition2"]}\n'
        f'Intersection: {counts["intersection"]}\n'
        f'Genomes with clusters: {len(retained)}\n'
        f'Genomes without clusters among input genomes: {len(all_genomes - retained.keys())}\n'
        f'Genomes with multiple clusters: {sum(len(c) > 1 for c in retained.values())}\n'
    )
    Path(str(prefix) + '.overview.txt').write_text(summary, encoding='utf-8')
    print(summary, end='')


if __name__ == '__main__':
    main()
