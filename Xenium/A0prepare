# %% 0. Imports and parameters
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from scipy.spatial import Delaunay, QhullError
from scipy import sparse
from scipy.sparse.csgraph import connected_components


def _cell_support_geometry(coords_um, bin_um=10.0):
    """Delaunay mesh of discretized cell centroids; triangle areas and longest edge in um."""
    p = np.asarray(coords_um, dtype=np.float64)
    p = p[np.isfinite(p).all(axis=1)]
    if len(p) < 3:
        raise ValueError('Less than 3 finite cell positions')
    # Bin for speed, keep average actual coordinates of each occupied cell bin.
    ij = np.floor((p-p.min(axis=0))/bin_um).astype(np.int64)
    _, inv = np.unique(ij, axis=0, return_inverse=True)
    n = np.bincount(inv)
    q = np.column_stack((np.bincount(inv, weights=p[:, 0])/n,
                         np.bincount(inv, weights=p[:, 1])/n))
    if len(q) < 3:
        raise ValueError('Too few unique spatial bins')
    triangles = Delaunay(q).simplices
    v = q[triangles]
    e01 = np.sum((v[:, 0]-v[:, 1])**2, axis=1)
    e12 = np.sum((v[:, 1]-v[:, 2])**2, axis=1)
    e20 = np.sum((v[:, 2]-v[:, 0])**2, axis=1)
    longest_edge2 = np.maximum.reduce([e01, e12, e20])
    t_area = np.abs((v[:,1,0]-v[:,0,0])*(v[:,2,1]-v[:,0,1])-
                    (v[:,1,1]-v[:,0,1])*(v[:,2,0]-v[:,0,0]))/2
    return q, triangles, t_area, longest_edge2


def _components_of_triangles(n_points, triangles, areas, min_component_area_mm2=0.01):
    """How many spatially disconnected sizeable areas remain in selected triangles?"""
    if len(triangles) == 0:
        return 0, 0.0
    edges = np.concatenate((triangles[:, [0,1]], triangles[:, [1,2]], triangles[:, [0,2]]))
    rows = np.r_[edges[:, 0], edges[:, 1]]
    cols = np.r_[edges[:, 1], edges[:, 0]]
    graph = sparse.csr_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                              shape=(n_points, n_points))
    n_comps, labels = connected_components(graph, directed=False)
    comp_area = np.bincount(labels[triangles[:, 0]], weights=areas, minlength=n_comps)/1e6
    substantive = comp_area[comp_area >= min_component_area_mm2]
    return int(len(substantive)), (float(comp_area.max()/comp_area.sum()) if comp_area.sum() else 0.0)


def estimate_tma_areas_from_cells(
    adata, sample_key='sample_std', xy_key='spatial_um',
    tech_key='tech_std', xenium_only=True, bin_um=10.0,
    edge_thresholds_um=(40.0, 60.0, 80.0), selected_edge_um=60.0,
    min_cells=50, max_plots=12, out_dir='estimated_TMA_areas',
    attach_to_obs=True, min_component_area_mm2=0.01,
):
    """
    Estimate cell-supported 2-D tissue area per Xenium TMA spot from centroids.
    Not a measured pathology tissue mask and not a local edge-correction area.
    Assumes obsm[xy_key] is in MICRONS and each sample_key identifies one TMA spot.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if sample_key not in adata.obs:
        raise KeyError(f'Missing obs[{sample_key!r}]')
    if xy_key not in adata.obsm:
        raise KeyError(f'Missing obsm[{xy_key!r}]')
    xy = np.asarray(adata.obsm[xy_key], dtype=np.float64)
    if xy.ndim != 2 or xy.shape[0] != adata.n_obs or xy.shape[1] < 2:
        raise ValueError('Spatial coordinates should have shape (n_cells, >=2)')
    xy = xy[:, :2]
    if not np.isfinite(xy).all():
        raise ValueError('Coordinates contain NaN/inf')
    if bin_um <= 0 or selected_edge_um <= 0:
        raise ValueError('bin_um and selected_edge_um must be positive')
    if selected_edge_um < np.sqrt(2)*bin_um:
        raise ValueError('Edge threshold is too small relative to the bin width')

    edges = sorted(set(float(e) for e in list(edge_thresholds_um)+[selected_edge_um]))
    # Do not mix platforms; CosMx FOV coordinates should not be combined into Xenium TMA geometries.
    use = np.ones(adata.n_obs, dtype=bool)
    if xenium_only:
        if tech_key in adata.obs:
            use = adata.obs[tech_key].astype('string').str.strip().str.casefold().eq('xenium').fillna(False).to_numpy()
        else:
            print(f'Warning: {tech_key!r} absent: treating all cells as Xenium; verify this.')
    sample_vec = adata.obs[sample_key].astype('string').str.strip()
    use &= sample_vec.notna().to_numpy() & sample_vec.ne('').fillna(False).to_numpy()
    ids_by_spot = pd.Series(np.flatnonzero(use)).groupby(sample_vec.iloc[np.flatnonzero(use)].to_numpy(), sort=False)
    rows = []
    plots_made = 0
    for sample, id_series in ids_by_spot:
        ids = id_series.to_numpy(dtype=np.int64)
        raw = xy[ids]
        record = {'sample_uid': str(sample), 'n_cells': len(ids), 'status': 'ok'}
        if len(ids) < min_cells:
            record.update(status='too_few_cells', estimated_tma_area_mm2=np.nan)
            rows.append(record)
            continue
        try:
            points, triangles, areas_um2, max_edge2 = _cell_support_geometry(raw, bin_um)
        except (ValueError, QhullError) as exc:
            record.update(status='triangulation_failed', estimated_tma_area_mm2=np.nan, error=str(exc)[:150])
            rows.append(record)
            continue
        record['n_mesh_points'] = len(points)
        record['convex_hull_area_mm2'] = float(areas_um2.sum()/1e6)
        for e in edges:
            mask_e = (max_edge2 <= e**2) & (areas_um2 > 0)
            record[f'area_edge_{int(e)}um_mm2'] = float(areas_um2[mask_e].sum()/1e6)
        chosen = (max_edge2 <= selected_edge_um**2) & (areas_um2 > 0)
        record['estimated_tma_area_mm2'] = float(areas_um2[chosen].sum()/1e6)
        record['fraction_of_convex_hull'] = (
            record['estimated_tma_area_mm2']/record['convex_hull_area_mm2']
            if record['convex_hull_area_mm2'] > 0 else np.nan)
        nc, frac = _components_of_triangles(len(points), triangles[chosen], areas_um2[chosen],
                                             min_component_area_mm2)
        record['n_components_ge_0p01mm2'] = nc
        record['largest_component_area_fraction'] = frac
        record['nominal_all_cell_density_per_mm2'] = (
            len(ids)/record['estimated_tma_area_mm2']
            if record['estimated_tma_area_mm2'] > 0 else np.nan)
        if record['estimated_tma_area_mm2'] == 0:
            record['status'] = 'zero_kept_area'
        # Check sensitivity to largest and smallest tested cutoff.
        a_lo = record[f'area_edge_{int(edges[0])}um_mm2']
        a_hi = record[f'area_edge_{int(edges[-1])}um_mm2']
        record['area_sensitivity_fraction'] = ((a_hi-a_lo)/record['estimated_tma_area_mm2']
                                                if record['estimated_tma_area_mm2'] > 0 else np.nan)
        if plots_made < max_plots:
            fig, ax = plt.subplots(figsize=(6.3, 6.3))
            if chosen.any():
                coll = PolyCollection(points[triangles[chosen]], facecolors='#8bd3c7',
                                      edgecolors='none', alpha=0.7, rasterized=True)
                ax.add_collection(coll)
            rng = np.random.default_rng(42)
            sub = raw if len(raw) <= 15000 else raw[rng.choice(len(raw), 15000, replace=False)]
            ax.scatter(sub[:, 0], sub[:, 1], s=0.3, c='#263f48', alpha=0.25,
                       rasterized=True)
            ax.set_aspect('equal', adjustable='box')
            ax.autoscale_view()
            ax.set_xlabel('X (µm)'); ax.set_ylabel('Y (µm)')
            ax.set_title(f'{sample} | cell-supported area ~ {record["estimated_tma_area_mm2"]:.3f} mm²\n'
                         f'edge ≤ {selected_edge_um:g} µm; n_cells={len(ids):,}')
            fig.tight_layout()
            safe_name = ''.join(c if c.isalnum() or c in '._-' else '_' for c in str(sample))
            fig.savefig(out / f'QC_TMA_area_{safe_name}.png', dpi=200, bbox_inches='tight')
            plt.close(fig)
            plots_made += 1
        rows.append(record)
        print(f'{sample}: n={len(ids):,} area≈{record["estimated_tma_area_mm2"]:.4f} mm² '
              f'(hull={record["convex_hull_area_mm2"]:.4f}, sensitivity={record["area_sensitivity_fraction"]:.1%})', flush=True)
    result = pd.DataFrame(rows)
    if result.empty:
        raise ValueError('No Xenium samples found: check tech_key, sample_key and values')
    result.to_csv(out / 'TMA_cell_supported_area_estimates.csv', index=False)
    if attach_to_obs:
        lut = result.set_index('sample_uid')['estimated_tma_area_mm2']
        matching = sample_vec.where(use)
        adata.obs['tma_area_est_mm2'] = matching.map(lut).to_numpy(dtype=float)
    return result


# %% 1. Run on your precomputed Xenium/CosMx spatial AnnData
# area_df = estimate_tma_areas_from_cells(
#     adata_sp, sample_key='sample_std', xy_key='spatial_um',
#     tech_key='tech_std', xenium_only=True,
#     bin_um=10, edge_thresholds_um=(40, 60, 80), selected_edge_um=60,
#     out_dir=OUT / 'TMA_area_from_spatial', max_plots=12
# )
# print(area_df[['sample_uid', 'n_cells', 'estimated_tma_area_mm2',
#                'area_edge_40um_mm2', 'area_edge_80um_mm2',
#                'area_sensitivity_fraction', 'status']].to_string(index=False))
# area_df.to_csv(OUT / 'TMA_area_from_spatial.csv', index=False)

area_df = estimate_tma_areas_from_cells(
    adata,
    sample_key="orig.ident",
    xy_key="spatial_um",
    tech_key="tech",
    xenium_only=True,
    bin_um=10,
    edge_thresholds_um=(40, 60, 80),
    selected_edge_um=60,
    min_cells=50,
    max_plots=1000,
    out_dir= "TMA_area_from_spatial"
)

print(area_df[[
    "sample_uid",
    "n_cells",
    "estimated_tma_area_mm2",
    "convex_hull_area_mm2",
    "area_sensitivity_fraction",
    "status"
]].head(20))
