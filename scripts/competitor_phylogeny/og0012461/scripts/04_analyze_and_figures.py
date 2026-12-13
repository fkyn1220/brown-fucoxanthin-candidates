#!/usr/bin/env python3
"""Analyse OG0012461 trees (exact candidate split UFBoot, patristic
distances, bitscore gap) and plot tree + distribution figures.
Reuses audit_response/stage2_phylogeny/scripts/plot_tree.py (parse/leaves/plot),
as stage4_og0012791/scripts/04_figure_trees.py does. UFBoot supports are read
from IQ-TREE .contree (consensus with support labels)."""
import csv, sys
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0012461"
sys.path.insert(0, str(BASE / 'audit_response/stage2_phylogeny/scripts'))
from plot_tree import parse, leaves, plot

def analyze(contree, label):
    root = parse(open(contree).read())
    allv = [x.name for x in leaves(root)]
    cand = {x for x in allv if x.startswith('CAND')}
    lines = [f'{label}: {contree.name}', f'taxa {len(allv)} candidates {sorted(cand)}']
    exact = []
    def rec(n):
        lv = {x.name for x in leaves(n)}
        if lv == cand or lv == set(allv) - cand:
            exact.append((n.support, len(lv), n.length))
        for c in n.children: rec(c)
    rec(root)
    lines.append(f'exact candidate split (clade==cand or complement): {exact}')
    # smallest clade containing all candidates + its non-candidate members
    clades = []
    def rec2(n):
        clades.append((n, [x.name for x in leaves(n)]))
        for c in n.children: rec2(c)
    rec2(root)
    containing = [(n, lv) for n, lv in clades if cand <= set(lv)]
    smallest = min(containing, key=lambda x: len(x[1]))
    lines.append(f'smallest clade containing all candidates: size {len(smallest[1])} '
                 f'support {smallest[0].support}')
    lines.append(f' non-candidate members: {[x for x in smallest[1] if x not in cand]}')
    # patristic distances
    parent = {}
    def rec3(n):
        for c in n.children: parent[id(c)] = n; rec3(c)
    rec3(root)
    def dist(a, b):
        anc, d, n = {}, 0.0, a
        while True:
            anc[id(n)] = d
            if id(n) not in parent: break
            d += n.length; n = parent[id(n)]
        d, n = 0.0, b
        while id(n) not in anc:
            d += n.length; n = parent[id(n)]
        return d + anc[id(n)]
    lv = leaves(root)
    for c in [x for x in lv if x.name.startswith('CAND')]:
        others = sorted((dist(c, x), x.name) for x in lv if not x.name.startswith('CAND'))[:3]
        refs = sorted((dist(c, x), x.name) for x in lv if x.name.startswith('REF'))[:2]
        lines.append(f'{c.name} nearest non-cand {[(round(d,3),n) for d,n in others]} '
                     f'nearest REF {[(round(d,3),n) for d,n in refs]}')
    txt = '\n'.join(lines)
    print(txt)
    return txt

def main():
    (OUT / 'figures').mkdir(exist_ok=True)
    specs = [
        ('OG0012461', 'full', 'OG0012461 PF00487 full-length tree'),
        ('OG0012461_domain_union', 'domain_union', 'OG0012461 PF00487 domain (union span) tree'),
        ('OG0012461_domain', 'domain_bestfrag', 'OG0012461 PF00487 domain (best fragment, stage4 procedure) tree'),
        ('OG0012461_sensitivity', 'sensitivity', 'OG0012461 PF00487 sensitivity tree (expanded paralogs + OG0009445)'),
    ]
    for prefix, tag, title in specs:
        contree = OUT / 'results' / f'{prefix}.contree'
        if not contree.exists():
            print('missing', contree); continue
        txt = analyze(contree, tag)
        (OUT / 'results' / f'tree_analysis_{tag}.txt').write_text(txt + '\n')
        iqtree = OUT / 'results' / f'{prefix}.iqtree'
        model = ''
        if iqtree.exists():
            for line in open(iqtree):
                if 'Best-fit model' in line:
                    model = line.strip(); break
        print(tag, model)
        plot(str(contree), str(OUT / 'figures' / f'fig_{prefix}_tree'),
             f'{title} (UFBoot)',
             'CAND (red) = reconstructed brown 5 spp (Ectocarpus sp. identical, dropped) '
             '+ Schizocladia CAM9935580.1; PARA = nearest DIAMOND paralogs B17+Schizocladia '
             '(240,009 proteins); REF (purple) = characterised PF00487 enzymes. '
             f'{model}. MAFFT, >50% gap columns removed. Support >=70 shown (blue).')

    # bitscore gap summary
    rows = list(csv.DictReader(open(OUT / 'results/diamond_best_subjects.csv')))
    cand_subj = {r['subject'] for r in rows if r['category'] == 'candidate'}
    cross = []
    for r in csv.reader(open(OUT / 'results/diamond_b17schizo.tsv'), delimiter='\t'):
        if r[1] in cand_subj and r[0].split('|')[1] != r[1].split('|')[0]:
            cross.append((float(r[7]), r[0], r[1], float(r[2])))
    brown_cross = [c for c in cross if 'Schizocladia' not in c[1] and 'Schizocladia' not in c[2]]
    para = [r for r in rows if r['category'] == 'paralog']
    with open(OUT / 'results/bitscore_gap.txt', 'w') as f:
        f.write(f"cross-species candidate bits (query recon/Schizo vs original member subjects): "
                f"min {min(cross)} max {max(cross)}\n")
        f.write(f"brown-brown cross bits min {min(brown_cross)} max {max(brown_cross)}\n")
        f.write(f"top paralog {para[0]}\n")
        f.write(f"gap brown-brown min / top paralog = {min(brown_cross)[0]/float(para[0]['bits']):.2f}x\n")
        f.write(f"gap all-candidate min / top paralog = {min(cross)[0]/float(para[0]['bits']):.2f}x\n")
    print(open(OUT / 'results/bitscore_gap.txt').read())

    # distribution figure
    dist = OUT / 'results/distribution30.csv'
    if dist.exists():
        rows = list(csv.DictReader(open(dist)))
        fig, axes = plt.subplots(1, 2, figsize=(11, 8),
                                 gridspec_kw={'width_ratios': [1, 1.6]})
        verdict_color = {'present': '#c0392b', 'weak_undetectable': '#e67e22', 'absent': '#bdc3c7'}
        ax = axes[0]
        for i, r in enumerate(rows):
            ax.barh(i, 1, color=verdict_color[r['RECON_verdict']])
            ax.text(0.02, i, f"{r['species']}  {r['RECON_verdict']}", va='center', fontsize=7)
        ax.set_xlim(0, 1); ax.set_xticks([]); ax.set_yticks([])
        ax.invert_yaxis(); ax.set_title('OG0012461 verdict (RECON queries)\npresent id>=0.30 cov>=0.50', fontsize=10)
        ax = axes[1]
        for i, r in enumerate(rows):
            cov = float(r['RECON_best_coverage']) if r['RECON_best_coverage'] else 0
            ident = float(r['RECON_best_identity']) if r['RECON_best_identity'] else 0
            ax.scatter(cov, ident, c=verdict_color[r['RECON_verdict']], s=45)
            if cov > 0 and ident < 0.99:
                ax.annotate(r['key'], (cov, ident), fontsize=6,
                            xytext=(3, 3), textcoords='offset points')
        ax.axvline(0.50, color='0.5', ls='--', lw=0.8)
        ax.axhline(0.30, color='0.5', ls='--', lw=0.8)
        ax.annotate('brown 5 spp (cov 1.0, id 1.0)', (1.0, 1.0), fontsize=7,
                    xytext=(-150, 6), textcoords='offset points')
        ax.annotate('no miniprot hit (11 spp)', (0, 0), fontsize=7,
                    xytext=(6, 6), textcoords='offset points')
        ax.set_xlabel('best-hit coverage'); ax.set_ylabel('best-hit identity')
        ax.set_title('30-species genome-direct search (miniprot best hit)', fontsize=10)
        fig.tight_layout()
        fig.savefig(OUT / 'figures/fig_distribution30.png', dpi=200)
        fig.savefig(OUT / 'figures/fig_distribution30.pdf')
        print('distribution figure done')

if __name__ == '__main__':
    main()
