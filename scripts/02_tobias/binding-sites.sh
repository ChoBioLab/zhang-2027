cat results/ms-seurat-annotation/*/ETV3_MA0763.2/beds/ETV3_MA0763.2_all.bed > resources/ETV3_binding_sites.bed
cat results/ms-seurat-annotation/*/ETV6_MA0645.2/beds/ETV6_MA0645.2_all.bed > resources/ETV6_binding_sites.bed
cat results/ms-seurat-annotation/*/CREM_MA0609.3/beds/CREM_MA0609.3_all.bed > resources/CREM_binding_sites.bed
cat results/ms-seurat-annotation/*/ZEB1_MA0103.4/beds/ZEB1_MA0103.4_all.bed > resources/ZEB1_binding_sites.bed
cat results/ms-seurat-annotation/*/IRF4_MA1419.2/beds/IRF4_MA1419.2_all.bed > resources/IRF4_binding_sites.bed
cat results/ms-seurat-annotation/*/Mafb_MA0117.3/beds/Mafb_MA0117.3_all.bed > resources/Mafb_binding_sites.bed
cat results/ms-seurat-annotation/*/MAFK_MA0496.4/beds/MAFK_MA0496.4_all.bed > resources/MAFK_binding_sites.bed
cat resources/ETV3_binding_sites.bed resources/ETV6_binding_sites.bed resources/ZEB1_binding_sites.bed > ETV3-ETV6-ZEB1_combined_binding_sites.bed
cat results/ms-seurat-annotation/ETV6_MA0645.2/beds/ETV6_MA0645.2_Dendritic-cell_footprints_bound.bed results/ms-seurat-annotation/ETV6_MA0645.2/beds/ETV6_MA0645.2_Macrophage_footprints_bound.bed results/ms-seurat-annotation/ETV6_MA0645.2/beds/ETV6_MA0645.2_Mast-cell_footprints_bound.bed results/ms-seurat-annotation/ZEB1_MA0103.4/beds/ZEB1_MA0103.4_Dendritic-cell_footprints_bound.bed results/ms-seurat-annotation/ZEB1_MA0103.4/beds/ZEB1_MA0103.4_Macrophage_footprints_bound.bed results/ms-seurat-annotation/ZEB1_MA0103.4/beds/ZEB1_MA0103.4_Mast-cell_footprints_bound.bed >ETV6-ZEB1_myeloid_bound.bed