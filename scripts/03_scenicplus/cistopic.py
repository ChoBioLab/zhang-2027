projdir = '/mnt/data1/jzhang/projects/perianal-cd/analysis/scenicplus/'
outdir = projdir + 'results/'
tmpdir = '/mnt/data1/jzhang/projects/perianal-cd/tmp/'
import os
import pandas as pd

path_to_blacklist = projdir + 'resources/hg38-blacklist.v2.bed'

# Create cisTopic object
from pycisTopic.cistopic_class import *
count_path = '/mnt/data1/jzhang/projects/perianal-cd/analysis/coreSC/output/output_2025-08-08_00.07.07/PerianalCD_cellbender-MultiomeReRun_ATAC.tsv'
# Optimized settings without C engine
count_matrix = pd.read_csv(
    count_path,
    sep='\t',
    index_col=0,
    # engine='c',  # Skip C engine since it's not available
    #low_memory=False,  # Read entire file at once (faster)
    #dtype='float32',   # Use 32-bit floats (saves memory)
    memory_map=True    # Use memory mapping for large files
)
# cistopic expect chr:start-end format
count_matrix.index = count_matrix.index.str.replace("-", ":", n=1)

cistopic_obj = create_cistopic_object(fragment_matrix=count_matrix, path_to_blacklist=path_to_blacklist)
cell_data = pd.read_csv('/mnt/data1/jzhang/projects/perianal-cd/analysis/scenicplus/resources/PerianalCD_cellbender-MultiomeReRun_metadata_corrected.csv', index_col=0)

# Append '___cisTopic' to all index values
cell_data.index = cell_data.index.str.replace("-", ".", n=1) + '___cisTopic'
# Convert seurat_clusters to categorical/factor
cell_data['seurat_clusters'] = cell_data['seurat_clusters'].astype('category')
cell_data['seurat_annotation'] = cell_data['seurat_annotation'].astype('category')
cell_data['seurat_bin'] = cell_data['seurat_bin'].astype('category')
cistopic_obj.add_cell_data(cell_data)

from pycisTopic.lda_models import *
models = run_cgs_models(cistopic_obj, n_topics=[15,30,40], n_cpu=16, n_iter=400, _temp_dir = tmpdir)
model=evaluate_models(models, select_model = None, return_model = True, metrics = 
                      ['Arun_2010','Cao_Juan_2009', 'Minmo_2011', 'loglikelihood'], plot_metrics = False, 
                      save = outdir + 'model_selection.pdf')
cistopic_obj.add_LDA_model(model)

from pycisTopic.clust_vis import *
find_clusters(cistopic_obj, target = 'cell', k = 17, res = [0.6], prefix = 'pycisTopic_', scale = True, split_pattern = '-')
run_umap(cistopic_obj, target  = 'cell', scale=True)

os.mkdir(outdir+'visualization')
plot_metadata(cistopic_obj, reduction_name='UMAP', variables = ['seurat_bin'], target='cell', num_columns=1, 
              text_size=10, dot_size=5, figsize=(5,5), save = outdir + 'visualization/UMAP_label.pdf')
plot_topic(cistopic_obj, reduction_name = 'UMAP', target = 'cell', num_columns=5, 
           save= outdir + 'visualization/UMAP_topic_contribution.pdf')

# Subset cistopic_obj to remove cells with "Unknown" seurat_annotation
cells_to_keep = cistopic_obj.cell_data[cistopic_obj.cell_data['seurat_annotation'] != 'Unknown'].index.tolist()
cistopic_obj = cistopic_obj.subset(cells=cells_to_keep, copy=True)

pickle.dump(cistopic_obj, open(outdir + 'cistopic_obj.pkl', 'wb'))

from pycisTopic.topic_binarization import *
region_bin_topics_otsu = binarize_topics(cistopic_obj, method='otsu')
from pycisTopic.diff_features import *
imputed_acc_obj = impute_accessibility(cistopic_obj, selected_cells=None, selected_regions=None, scale_factor=10**6)
normalized_imputed_acc_obj = normalize_scores(imputed_acc_obj, scale_factor=10**4)
variable_regions = find_highly_variable_features(normalized_imputed_acc_obj, plot = True, 
                                                 save = outdir + 'visualization/DAR_HVR_plot.pdf')
markers_dict_bin = find_diff_features(cistopic_obj, imputed_acc_obj, variable='seurat_bin', var_features=variable_regions, 
                                      split_pattern = '-')
markers_dict_anno = find_diff_features(cistopic_obj, imputed_acc_obj, variable='seurat_annotation', 
                                          var_features=variable_regions, split_pattern = '-')

from pycisTopic.clust_vis import plot_imputed_features
# plot_imputed_features(
#     cistopic_obj,
#     reduction_name='UMAP',
#     imputed_data=imputed_acc_obj,
#     features=[markers_dict[x].index.tolist()[0] for x in ['BG', 'GC', 'INH_SST', 'COP']],
#     scale=False,
#     num_columns=4
# )
os.makedirs(outdir + 'region_sets')
os.makedirs(os.path.join(outdir, "region_sets", "Topics_otsu"), exist_ok = True)
os.makedirs(os.path.join(outdir, "region_sets", "DARs_bin"), exist_ok = True)
os.makedirs(os.path.join(outdir, "region_sets", "DARs_anno"), exist_ok = True)

from pycisTopic.utils import region_names_to_coordinates
for topic in region_bin_topics_otsu:
    region_names_to_coordinates(
        region_bin_topics_otsu[topic].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "region_sets", "Topics_otsu", f"{topic}.bed"),
        sep = "\t",
        header = False, index = False
    )

for cell_type in markers_dict_bin:
    safe_cell_type = cell_type.replace("/", "_").replace(" ", "-")
    region_names_to_coordinates(
        markers_dict_bin[cell_type].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "region_sets", "DARs_bin", f"{safe_cell_type}.bed"),
        sep = "\t",
        header = False, index = False
    )

for cell_type in markers_dict_anno:
    # Replace "/" with "_" to avoid file path issues
    safe_cell_type = cell_type.replace("/", "_").replace(" ", "-")
    region_names_to_coordinates(
        markers_dict_anno[cell_type].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "region_sets", "DARs_anno", f"{safe_cell_type}.bed"),
        sep = "\t",
        header = False, index = False
    )

cells_to_keep = cistopic_obj.cell_data[cistopic_obj.cell_data['seurat_bin'].isin(['Stromal', 'Myeloid'])].index.tolist()
myeloid_obj = cistopic_obj.subset(cells=cells_to_keep, copy=True)
models = run_cgs_models(ms_obj, n_topics=[5,10,15,30,40], n_cpu=36, n_iter=500, _temp_dir = tmpdir)
model=evaluate_models(models, select_model = None, return_model = True, metrics = 
                      ['Arun_2010','Cao_Juan_2009', 'Minmo_2011', 'loglikelihood'], plot_metrics = False, 
                      save = outdir + 'ms_model_selection.pdf')
ms_obj.add_LDA_model(model)

find_clusters(ms_obj, target = 'cell', k = 17, res = [0.6], prefix = 'pycisTopic_', scale = True, split_pattern = '-')
run_umap(ms_obj, target  = 'cell', scale=True)

plot_metadata(ms_obj, reduction_name='UMAP', variables = ['seurat_bin'], target='cell', num_columns=1, 
              text_size=10, dot_size=5, figsize=(5,5), save = outdir + 'visualization/ms_UMAP_label.pdf')
plot_topic(ms_obj, reduction_name = 'UMAP', target = 'cell', num_columns=5, 
           save= outdir + 'visualization/ms_UMAP_topic_contribution.pdf')

region_bin_topics_otsu = binarize_topics(ms_obj, method='otsu')
imputed_acc_obj = impute_accessibility(ms_obj, selected_cells=None, selected_regions=None, scale_factor=10**6)
normalized_imputed_acc_obj = normalize_scores(imputed_acc_obj, scale_factor=10**4)
variable_regions = find_highly_variable_features(normalized_imputed_acc_obj, plot = True, 
                                                 save = outdir + 'visualization/ms_DAR_HVR_plot.pdf')
markers_dict_bin = find_diff_features(ms_obj, imputed_acc_obj, variable='seurat_bin', var_features=variable_regions, 
                                      split_pattern = '-')
markers_dict_anno = find_diff_features(ms_obj, imputed_acc_obj, variable='seurat_annotation', 
                                          var_features=variable_regions, split_pattern = '-')

os.makedirs(outdir + 'ms_region_sets')
os.makedirs(os.path.join(outdir, "ms_region_sets", "Topics_otsu"), exist_ok = True)
os.makedirs(os.path.join(outdir, "ms_region_sets", "DARs_bin"), exist_ok = True)
os.makedirs(os.path.join(outdir, "ms_region_sets", "DARs_anno"), exist_ok = True)

for topic in region_bin_topics_otsu:
    region_names_to_coordinates(
        region_bin_topics_otsu[topic].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "ms_region_sets", "Topics_otsu", f"{topic}.bed"),
        sep = "\t",
        header = False, index = False
    )

for cell_type in markers_dict_bin:
    safe_cell_type = cell_type.replace("/", "_").replace(" ", "-")
    region_names_to_coordinates(
        markers_dict_bin[cell_type].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "ms_region_sets", "DARs_bin", f"{safe_cell_type}.bed"),
        sep = "\t",
        header = False, index = False
    )

for cell_type in markers_dict_anno:
    # Replace "/" with "_" to avoid file path issues
    safe_cell_type = cell_type.replace("/", "_").replace(" ", "-")
    region_names_to_coordinates(
        markers_dict_anno[cell_type].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "ms_region_sets", "DARs_anno", f"{safe_cell_type}.bed"),
        sep = "\t",
        header = False, index = False
    )

pickle.dump(ms_obj, open(outdir + 'ms_obj.pkl', 'wb'))


cells_to_keep = cistopic_obj.cell_data[cistopic_obj.cell_data['seurat_bin'].isin(['Myeloid'])].index.tolist()
myeloid_obj = cistopic_obj.subset(cells=cells_to_keep, copy=True)
models = run_cgs_models(myeloid_obj, n_topics=[5,10,15,30,40], n_cpu=36, n_iter=500, _temp_dir = tmpdir)
model=evaluate_models(models, select_model = None, return_model = True, metrics = 
                      ['Arun_2010','Cao_Juan_2009', 'Minmo_2011', 'loglikelihood'], plot_metrics = False, 
                      save = outdir + 'myeloid_model_selection.pdf')
myeloid_obj.add_LDA_model(model)

find_clusters(myeloid_obj, target = 'cell', k = 17, res = [0.6], prefix = 'pycisTopic_', scale = True, split_pattern = '-')
run_umap(myeloid_obj, target  = 'cell', scale=True)

plot_metadata(myeloid_obj, reduction_name='UMAP', variables = ['seurat_bin'], target='cell', num_columns=1, 
              text_size=10, dot_size=5, figsize=(5,5), save = outdir + 'visualization/myeloid_UMAP_label.pdf')
plot_topic(myeloid_obj, reduction_name = 'UMAP', target = 'cell', num_columns=5, 
           save= outdir + 'visualization/myeloid_UMAP_topic_contribution.pdf')

region_bin_topics_otsu = binarize_topics(myeloid_obj, method='otsu')
imputed_acc_obj = impute_accessibility(myeloid_obj, selected_cells=None, selected_regions=None, scale_factor=10**6)
normalized_imputed_acc_obj = normalize_scores(imputed_acc_obj, scale_factor=10**4)
variable_regions = find_highly_variable_features(normalized_imputed_acc_obj, plot = True, 
                                                 save = outdir + 'visualization/myeloid_DAR_HVR_plot.pdf')
markers_dict_anno = find_diff_features(myeloid_obj, imputed_acc_obj, variable='seurat_annotation', 
                                          var_features=variable_regions, split_pattern = '-')

os.makedirs(outdir + 'myeloid_region_sets')
os.makedirs(os.path.join(outdir, "myeloid_region_sets", "Topics_otsu"), exist_ok = True)
os.makedirs(os.path.join(outdir, "myeloid_region_sets", "DARs_anno"), exist_ok = True)

for topic in region_bin_topics_otsu:
    region_names_to_coordinates(
        region_bin_topics_otsu[topic].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "myeloid_region_sets", "Topics_otsu", f"{topic}.bed"),
        sep = "\t",
        header = False, index = False
    )

for cell_type in markers_dict_anno:
    # Replace "/" with "_" to avoid file path issues
    safe_cell_type = cell_type.replace("/", "_").replace(" ", "-")
    region_names_to_coordinates(
        markers_dict_anno[cell_type].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(outdir, "myeloid_region_sets", "DARs_anno", f"{safe_cell_type}.bed"),
        sep = "\t",
        header = False, index = False
    )

pickle.dump(myeloid_obj, open(outdir + 'myeloid_obj.pkl', 'wb'))

