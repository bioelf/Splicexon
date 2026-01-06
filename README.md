# Splicexon
**Overview**

This repository provides benchmarking results and training experiments for state-of-the-art splice prediction tools, with a specific focus on exonic splice-altering variants.

The main repository includes precision–recall (PR) curve evaluations of the following tools:

- Pangolin
- SpliceAI
- SPiP
- Spliceformer
- SpliceTransformer

All tools are evaluated using:

- MFASS dataset

- SPiP validation dataset

**Pangolin Training Experiments:**

The pangolin_training branch contains Pangolin retraining experiments using three different training configurations, designed to assess the impact of expanded RNA-seq data and exonic splice variants.

**Train1_0 — Human Exonic Variant Augmentation**

- Pangolin trained with addition of locations of newly collected human exonic splice-altering variants

- Only the human training dataset was updated

- Training data for all other species and tissues remains unchanged

**Train2_0 — Large-Scale Multi-Species RNA-seq Training**

- Pangolin trained with the largest RNA-seq collection assembled to date inncluding four species and four tissues

- Designed to evaluate the effect of broader transcriptomic coverage

**Train3_0 — Updated Human RNA-seq Training**

- Pangolin trained using updated human RNA-seq data

- Training datasets for non-human species were kept identical to the original Pangolin setup

- Enables controlled assessment of human-specific data updates

**Training Code and Dependencies**

All Pangolin training scripts used in this study are based on the original implementation and are available at:

🔗 https://github.com/tkzeng/Pangolin_train

All training stages were carried out on a server within the TÜBİTAK TRUBA infrastructure, equipped with 32 × 2 CPUs and 4 × Nvidia H200 (or H100) GPUs, Intel(R) Xeon(R) GOLD 6548Y+ 2.5 GHz processors, 5 TFlops & 4 × 34 TFlops compute performance, and 1 TB & 4 × 141 GB HBM memory. 

**References:**

1. Zeng, T., & Li, Y. I. (2022). Predicting RNA splicing from DNA sequence using Pangolin. Genome Biology, 23(1), 1–18. https://doi.org/10.1186/s13059-022-02664-4
2. Leman, R., Parfait, B., Vidaud, D., Girodon, E., Pacot, L., Le Gac, G., Ka, C., Ferec, C., Fichou, Y., Quesnelle, C., Aucouturier, C., Muller, E., Vaur, D., Castera, L., Boulouard, F., Ricou, A., Tubeuf, H., Soukarieh, O., Gaildrat, P., … Krieger, S. (2022). SPiP: Splicing Prediction Pipeline, a machine learning tool for massive detection of exonic and intronic variant effects on mRNA splicing. Human Mutation, 43(12), 2308–2323. https://doi.org/10.1002/humu.24491
3. Jaganathan, K., Kyriazopoulou Panagiotopoulou, S., McRae, J. F., Darbandi, S. F., Knowles, D., Li, Y. I., Kosmicki, J. A., Arbelaez, J., Cui, W., Schwartz, G. B., Chow, E. D., Kanterakis, E., Gao, H., Kia, A., Batzoglou, S., Sanders, S. J., & Farh, K. K. H. (2019). Predicting Splicing from Primary Sequence with Deep Learning. Cell, 176(3), 535-548.e24. https://doi.org/10.1016/j.cell.2018.12.015
4. Jónsson, B. A., Halldórsson, G. H., Árdal, S., Rögnvaldsson, S., Einarsson, E., Sulem, P., Guðbjartsson, D. F., Melsted, P., Stefánsson, K., & Úlfarsson, M. (2024). Transformers significantly improve splice site prediction. Communications Biology, 7(1), 1–9. https://doi.org/10.1038/s42003-024-07298-9
5. You, N., Liu, C., Gu, Y., Wang, R., Jia, H., Zhang, T., Jiang, S., Shi, J., Chen, M., Guan, M. X., Sun, S., Pei, S., Liu, Z., & Shen, N. (2024). SpliceTransformer predicts tissue-specific splicing linked to human diseases. Nature Communications , 15(1), 1–18. https://doi.org/10.1038/s41467-024-53088-6
6. Cheung, R., Insigne, K. D., Yao, D., Burghard, C. P., Wang, J., Hsiao, Y. H. E., Jones, E. M., Goodman, D. B., Xiao, X., & Kosuri, S. (2019). A Multiplexed Assay for Exon Recognition Reveals that an Unappreciated Fraction of Rare Genetic Variants Cause Large-Effect Splicing Disruptions. Molecular Cell, 73(1), 183-194.e8. https://doi.org/10.1016/j.molcel.2018.10.037
7. Sullivan, P. J., Quinn, J. M. W., Wu, W., Pinese, M., & Cowley, M. J. (2024). SpliceVarDB: A comprehensive database of experimentally validated human splicing variants. American Journal of Human Genetics, 111(10), 2164–2175. https://doi.org/10.1016/j.ajhg.2024.08.002
