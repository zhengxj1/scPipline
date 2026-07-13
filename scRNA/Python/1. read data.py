import diopy
import scanpy as sc
import numpy as np 
import pandas as pd 
from glob import glob
import re
import seaborn as sns
import matplotlib.pyplot as plt 
from tqdm import tqdm
import os
from collections import Counter
import time
import cosg as cosg
%matplotlib inline
import pickle

#%% 1. 数据读取
files=os.listdir()
#%% ## 读取10X mtx
data_dic = {}
for i in tqdm(files):
    sample_name = i
    # cache=True 会存储读取文件时候的缓存，下次再读取就很快了
    adata = sc.read_10x_mtx(i,var_names='gene_symbols',cache=True)
    sc.pp.filter_cells(adata, min_genes=200)
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    adata.obs_names = f"{sample_name}_" + adata.obs_names
    data_dic[sample_name] = adata

for key, adata in data_dic.items():
    print(f"{key} has shape: {adata.shape}")
adata = sc.concat(data_dic,label='orig.ident')
  

#读取h5
data_dic = {}
for i in tqdm(files):
    sample_name = i[:-3]
    # cache=True 会存储读取文件时候的缓存，下次再读取就很快了
    adata =sc.read_10x_h5(i)
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    adata.obs_names = f"{sample_name}_" + adata.obs_names
    data_dic[sample_name] = adata
    
adata = sc.concat(data_dic,label='orig.ident')  
adata.obs['orig.ident'].value_counts()

#读取R 导出的h5
adata_dict = {}
for file in files:
    try:
        # 提取不带后缀的文件名作为键
        key = file.replace('.h5', '')
        # 读取h5文件并存储到字典
        adata = diopy.input.read_h5(file)
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)
        adata.var_names_make_unique()
        adata.obs_names_make_unique()
        adata_dict[key] = adata
        print(f"成功读取: {file}")
    except Exception as e:
        print(f"读取失败 {file}: {str(e)}")

for key, adata in adata_dict.items():
    print(f"{key} has shape: {adata.shape}")

adata = sc.concat(adata_dict,label='orig.ident', join='outer',index_unique='_')
#adata = sc.concat(adata_dict,label='orig.ident', join='inner',index_unique='_')

adata.obs['orig.ident'].value_counts()
adata.obs_names_make_unique()
adata.var_names_make_unique()


添加metadata
metadata = pd.read_csv("meta20260330.csv", index_col=0)
common_cells = adata.obs_names.intersection(metadata.index)
print(f"adata 原有细胞数: {adata.n_obs}")
print(f"metadata 中有的细胞数: {len(metadata)}")
print(f"两者匹配上的共有细胞数: {len(common_cells)}")
adata_filtered = adata[common_cells].copy()
# 使用 join 方法是最安全的，它会严格按照细胞名 (Index) 进行一对一映射拼接
adata_filtered.obs = adata_filtered.obs.join(metadata, rsuffix='_new')

meta_df = pd.read_csv("metadata.csv", index_col=0)
adata_filtered = adata[adata.obs_names.isin(meta_df.index)].copy()
adata_filtered.obs = adata_filtered.obs.join(
    meta_df, how="inner",  rsuffix="_new"
)

