projdir = '/mnt/data1/jzhang/projects/perianal-cd/analysis/scenicplus/'
outdir = projdir + 'results/'
tmpdir = '/mnt/data1/jzhang/projects/perianal-cd/tmp/'
import os
import pandas as pd

import pyranges as pr
from pycistarget.utils import region_names_to_coordinates
region_sets = {}
region_sets['topics_otsu'] = {}
#region_sets['DARs_bin'] = {}
#region_sets['DARs_majvote'] = {}
for topic in region_bin_topics_otsu.keys():
	regions = region_bin_topics_otsu[topic].index[region_bin_topics_otsu[topic].index.str.startswith('chr')] #only keep regions on known chromosomes
	region_sets['topics_otsu'][topic] = pr.PyRanges(region_names_to_coordinates(regions))
# for DAR in markers_dict_bin.keys():
# 	regions = markers_dict_bin[DAR].index[markers_dict_bin[DAR].index.str.startswith('chr')]
# 	region_sets['DARs_bin'][DAR] = pr.PyRanges(region_names_to_coordinates(regions))
# for DAR in markers_dict_majvote.keys():
# 	regions = markers_dict_majvote[DAR].index[markers_dict_majvote[DAR].index.str.startswith('chr')]
# 	region_sets['DARs_majvote'][DAR] = pr.PyRanges(region_names_to_coordinates(regions))
for key in region_sets.keys():
	print(f'{key}: {region_sets[key].keys()}')
 
rankings_db = projdir + 'resources/hg38_screen_v10_clust.regions_vs_motifs.rankings.feather'
scores_db = projdir + 'resources/hg38_screen_v10_clust.regions_vs_motifs.scores.feather'
motif_annotation = projdir + 'resources/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl'
from scenicplus.wrappers.run_pycistarget import run_pycistarget
run_pycistarget(region_sets = region_sets,species = 'homo_sapiens', 
                save_path = os.path.join(outdir, 'motifs'), ctx_db_path = rankings_db, 
                dem_db_path = scores_db, path_to_motif_annotations = motif_annotation, run_without_promoters = True,
                n_cpu = 30, _temp_dir = os.path.join(tmpdir, 'ray_spill'), annotation_version = 'v10nr_clust')