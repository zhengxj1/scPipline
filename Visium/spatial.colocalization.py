#! usr/python
####zhaoyunfei
####20240711
####https://liana-py.readthedocs.io/en/latest/notebooks/misty.html\

import argparse

parse=argparse.ArgumentParser(description='spatial.colocalization')
parse.add_argument('--input',help='the input file of spatial h5ad ,note: after cell2location',type=str,required = True)
parse.add_argument('--outdir',help='the analysis dir',type=str)
parse.add_argument('--sample',help='the sample name',type=str,required = True)
argv = parse.parse_args()

spatial = argv.input
outdir = argv.outdir
sample = argv.sample

import scanpy as sc
import squidpy as sq
import decoupler as dc
import plotnine as p9
import liana as li
import matplotlib.pyplot as plt
from liana.method import MistyData, genericMistyData, lrMistyData
from liana.method.sp import RandomForestModel, LinearModel, RobustLinearModel

adata = sc.read(spatial)

adata.layers['counts'] = adata.X.copy()

sc.pp.normalize_total(adata, target_sum=1e4)

sc.pp.log1p(adata)

sc.pl.spatial(adata, color=[None, 'celltype_niche'], size=1.3, palette='Set1')

plt.savefig(outdir + '/' + sample + '.spatial.niche.png',bbox_inches = 'tight',dpi = 500)

comps = li.ut.obsm_to_adata(adata, 'compositions')

####cell cell
misty = genericMistyData(intra=comps, extra=comps, cutoff=0.05, bandwidth=200, n_neighs=6)

misty(model=RandomForestModel, n_jobs=10, verbose = True)

li.pl.interactions(misty, view='juxta', return_fig=True, figure_size=(7,5)) + p9.scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0)

plt.savefig(outdir + '/' + sample + '.spatial.misty.celltype.colocalization.png',bbox_inches = 'tight',dpi = 500)

####通路
# obtain genesets
progeny = dc.get_progeny(organism='human', top=500)

# use multivariate linear model to estimate activity
dc.run_mlm(mat=adata,net=progeny,source='source',target='target',weight='weight',verbose=True,use_raw=False)

# extract progeny activities as an AnnData object
acts_progeny = li.ut.obsm_to_adata(adata, 'mlm_estimate')

###Running MISTy
misty = genericMistyData(intra=comps, extra=acts_progeny, cutoff=0.05, bandwidth=200, n_neighs=6)

####Learn Relationships with MISTy
misty(model=RandomForestModel, n_jobs=10, verbose = True)

li.pl.contributions(misty, return_fig=True)

plt.savefig(outdir + '/' + sample + '.spatial.misty.contributions.png',bbox_inches = 'tight',dpi = 500)

li.pl.interactions(misty, view='juxta', return_fig=True, figure_size=(7,5)) + p9.scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0)

plt.savefig(outdir + '/' + sample + '.spatial.misty.celltype.pathway.png',bbox_inches = 'tight',dpi = 500)

####TF
# get TF prior knowledge
net = dc.get_collectri()
# Estimate activities
dc.run_ulm(mat=adata,net=net,verbose=True,use_raw=False)

# extract activities
acts_tfs = li.ut.obsm_to_adata(adata, 'ulm_estimate')

# Calculate spatial neighbors
li.ut.spatial_neighbors(acts_tfs, cutoff=0.1, bandwidth=200, set_diag=False)

# transfer spatial information to progeny activities
# NOTE: spatial connectivities can differ between views, but in this case we will use the same
acts_progeny.obsm['spatial'] = acts_tfs.obsm['spatial']
acts_progeny.obsp['spatial_connectivities'] = acts_tfs.obsp['spatial_connectivities']
###Build an object with custom views:

misty = MistyData(data={"intra": comps, "TFs": acts_tfs, "Pathways": acts_progeny})

misty(model=LinearModel, verbose=True, bypass_intra=True)

li.pl.interactions(misty, view='TFs', top_n=20) + p9.labs(x='Transcription Factor', y='Cell type') + p9.theme_bw(base_size=14) + p9.theme(axis_text_x=p9.element_text(rotation=90, size=13)) + p9.scale_fill_gradient2(low='blue', mid='white', high='red')

plt.savefig(outdir + '/' + sample + '.spatial.misty.celltype.TF.png',bbox_inches = 'tight',dpi = 500)

####Ligand-Receptor Misty
sc.pp.highly_variable_genes(adata)

hvg = adata.var[adata.var['highly_variable']].index

misty = lrMistyData(adata[:, hvg], bandwidth=200, set_diag=False, cutoff=0.01, nz_threshold=0.1)

li.pl.interactions(misty, view='extra', return_fig=True, figure_size=(6, 5), top_n=25, key=abs) + p9.scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) + p9.labs(y='Receptor', x='Ligand')

plt.savefig(outdir + '/' + sample + '.spatial.misty.spatial.LR.png',bbox_inches = 'tight',dpi = 500)


