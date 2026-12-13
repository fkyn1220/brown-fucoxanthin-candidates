#!/usr/bin/env python3
import csv, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
OUT=os.path.join(BASE,'partner_search/partner/results')
FIG=os.path.join(BASE,'partner_search/partner/figures')
os.makedirs(FIG,exist_ok=True)
SPECIES=['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera',
 'Sargassum_hemiphyllum','Undaria_pinnatifida','Hydrurus_foetidus','Phaeodactylum_tricornutum',
 'Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens',
 'Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata','Microchloropsis_gaditana','Nannochloropsis_oceanica']
SHORT=['E.siliculosus','Ectocarpus sp.','S.japonica','S.sculpera','S.hemiphyllum','U.pinnatifida',
 'H.foetidus','P.tricornutum','T.pseudonana','F.solaris','S.marinoi','P.pungens','I.galbana',
 'P.parvum','P.calceolata','M.gaditana','N.oceanica']
prof={r['orthogroup']:r for r in csv.DictReader(open(os.path.join(BASE,'orthogroups/results/orthogroup_profiles.csv')))}
ROWS=[('OG0010211','oxygenase candidate (PF01494)'),
 ('OG0009754','partner cand.1 Pyr_redox PF07992/PF00070'),
 ('OG0007531','partner cand.2 FAD_binding_1(part)+NAD_binding_1'),
 ('OG0007167','partner cand.3 Flavin_Reduct PF01613'),
 ('OG0004930','other PF01613 OG (shared)'),
 ('OG0000949','FNR-like PF00258+PF00667+PF00175 (shared)'),
 ('OG0001048','strict PF00175 only, peroxidase annot.'),
 ('OG0009428','strict PF01494 other oxygenase')]
M=np.array([[int(prof[og][f'cnt_{s}']) for s in SPECIES] for og,_ in ROWS])
fig,ax=plt.subplots(figsize=(11,4.2))
im=ax.imshow(np.clip(M,0,3),cmap='YlGnBu',vmin=0,vmax=3,aspect='auto')
ax.set_xticks(range(len(SPECIES))); ax.set_xticklabels(SHORT,rotation=45,ha='left',fontsize=8)
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels([f'{og}  {lab}' for og,lab in ROWS],fontsize=8)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax.text(j,i,str(M[i,j]),ha='center',va='center',fontsize=8,
                color='white' if M[i,j]>=2 else 'black')
for x in (5.5,6.5,14.5): ax.axvline(x,color='black',lw=1.2)
ax.text(2.5,-1.15,'brown algae (6)',ha='center',fontsize=9)
ax.text(6,-1.15,'Hyd.',ha='center',fontsize=9)
ax.text(10.5,-1.15,'A-only fucoxanthin producers (8)',ha='center',fontsize=9)
ax.text(15.5,-1.15,'outside (2)',ha='center',fontsize=9)
ax.set_title('Copy number per species: OG0010211 and partner candidates (17 species)',fontsize=10,pad=28)
fig.colorbar(im,ax=ax,label='copy number (clipped at 3)',shrink=0.9)
fig.tight_layout()
fig.savefig(os.path.join(FIG,'fig_partner_distribution.png'),dpi=300)
fig.savefig(os.path.join(FIG,'fig_partner_distribution.pdf'))
print(M)

# assessment CSV: manual verdicts for the 27 distribution-matched OGs
VERDICT={
 'OG0001048':('reject','peroxidase annotation, 744-1627aa, PF00175 weak/partial in 8/25 members; not a flavin reductase architecture'),
 'OG0007267':('reject_fragment','51-75aa fragments; multiple partial FAD HMM hits on same short fragment'),
 'OG0009428':('not_partner','PF01494 oxygenase-like itself; GA hit only in 2/6 members'),
 'OG0009532':('not_partner','PF01494 oxygenase-like itself, 705-1116aa'),
 'OG0009754':('partner_candidate_1','strict distribution (brown6/neg0), all 6 members PF07992 strong, 382-499aa Pyr_redox; precedent as dedicated flavin reductase is weak (disulphide-reductase family)'),
 'OG0010211':('self','the oxygenase candidate itself'),
 'OG0010448':('not_partner','FMO-like oxygenase itself, partial hits'),
 'OG0007531':('partner_candidate_2','brown5/neg0, PF00667 C-terminal part + PF00175 in all 8 members, 134-213aa; S.sculpera missing, partial FAD domain, fragment/truncation suspicion'),
 'OG0007167':('partner_candidate_3_shared','PF01613 flavin reductase, strong hits all members, 175-246aa; brown5 but A-only 2 + Hydrurus, Sargassum missing (no PF01613 in its proteome)'),
}
cand=list(csv.DictReader(open(os.path.join(OUT,'partner_candidates_distribution_matched.csv'))))
with open(os.path.join(OUT,'partner_candidates_assessed.csv'),'w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['orthogroup','verdict','rationale','in_strict','n_brown','n_Aonly','n_outside','hydrurus',
                'n_proteins','median_len','pfams','pfam_tiers','brown_hit_species']+[f'cnt_{s}' for s in SPECIES])
    for c in cand:
        v,r=VERDICT.get(c['orthogroup'],('not_dedicated',
            'distribution not brown-specific (negative-side species present) and/or housekeeping paralog clade; shared reductase use not excluded'))
        w.writerow([c['orthogroup'],v,r,c['in_strict'],c['n_brown'],c['n_Aonly'],c['n_outside'],
                    c['hydrurus'],c['n_proteins'],c['median_len'],c['pfams'],c['pfam_tiers'],
                    c['brown_hit_species']]+[c[f'cnt_{s}'] for s in SPECIES])
print('assessed',len(cand))
