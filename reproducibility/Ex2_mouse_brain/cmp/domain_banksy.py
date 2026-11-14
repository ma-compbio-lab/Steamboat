# %%
from pathlib import Path
import random
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

# Run from Ex2_mouse_brain. Set True to fit BANKSY again.
rerun = False
data_dir = Path('../data/Ex2_mouse_brain')
labels_dir = Path('../data/cluster_assignments/banksy')
result_dir = Path('output')
result_dir.mkdir(exist_ok=True)
stem = 'banksy_spatial_domain'
annotation_key = 'parcellation_division'

random_seed = 1234
cluster_algorithm = 'leiden'
coord_keys = ('x', 'y', 'spatial')
num_clusters = 20
resolutions = [0.9]
pca_dims = [20]
lambda_list = [0.8]
k_geom = 15
max_m = 1
nbr_weight_decay = 'scaled_gaussian'

# %%
if rerun:
    import scanpy as sc
    from banksy.initialize_banksy import initialize_banksy
    from banksy.run_banksy import run_banksy_multiparam
    from banksy_utils.color_lists import spagcn_color

    np.random.seed(random_seed)
    random.seed(random_seed)
    all_adata = sc.read_h5ad(data_dir / 'Zhuang-ABCA-1-labeled.h5ad')
    obs = all_adata.obs
    output_folder = result_dir / 'banksy_segmentation'
    output_folder.mkdir(exist_ok=True)
else:
    with h5py.File(data_dir / 'Zhuang-ABCA-1-labeled.h5ad', 'r') as f:
        obs = read_elem(f['obs'])

# %%
scores = []
for i, section in enumerate(pd.unique(obs['brain_section_label'])):
    truth = obs.loc[obs['brain_section_label'] == section, annotation_key]
    if rerun:
        adata = all_adata[truth.index].copy()
        try:
            banksy_dict = initialize_banksy(
                adata, coord_keys, k_geom,
                nbr_weight_decay=nbr_weight_decay, max_m=max_m,
                plt_edge_hist=True, plt_nbr_weights=True,
                plt_agf_angles=False, plt_theta=False,
            )
            results_df = run_banksy_multiparam(
                adata, banksy_dict, lambda_list, resolutions,
                color_list=spagcn_color * 10, max_m=max_m,
                filepath=str(output_folder), key=coord_keys,
                pca_dims=pca_dims, annotation_key=annotation_key,
                max_labels=num_clusters, cluster_algorithm=cluster_algorithm,
                match_labels=False, savefig=False, add_nonspatial=False,
                variance_balance=False,
            )
            labels = pd.Series(results_df['labels'].iloc[0].dense,
                               index=adata.obs_names, name='banksy')
            labels.to_csv(output_folder / f'{stem}_{i}.csv')
        except Exception as exc:
            print(f'BANKSY section {i} failed: {exc}')
            scores.append({'ARI': np.nan, 'NMI': np.nan})
            continue
    else:
        label_path = labels_dir / f'{stem}_{i}.csv'
        # Eight sections have no original BANKSY partition; retain blank rows.
        if not label_path.exists():
            scores.append({'ARI': np.nan, 'NMI': np.nan})
            continue
        labels = pd.read_csv(label_path, index_col=0, dtype=str)['banksy'].loc[truth.index]

    scores.append({
        'ARI': adjusted_rand_score(truth, labels),
        'NMI': normalized_mutual_info_score(truth, labels, average_method='arithmetic'),
    })

# %%
df = pd.DataFrame(scores, columns=['ARI', 'NMI'])
df.to_csv(result_dir / f'{stem}.csv')
df
