# Mixed methods for predictor vector development

Includes "ENet", "GLM", "LASSO","Ridge", "KNN", "RF", "SVM", "PLS", "XGB", "NNet","NB" for dimensionality reduction
and "Pearson", "Spearman", "Kendall", "MI", "LASSO", "ENet", "Boruta", "RFE", and "PCA" for classification/regression

For simple LASSO workflow, use radiomics_common.R, start from line 701.

M Chen Version 2.0 2025.11.24 (adapted from original code by K Linton-Reid)

# TabPFN3 classifier Add-on (tabular data FM)


https://github.com/PriorLabs/TabPFN/tree/main


1. Create the Conda environment (requires python 3.10 or above):

```bash
conda create -n tabPFN python=3.11 -y
```

2. Activate the environment:

```bash
conda activate tabPFN
```

3. Install required packages:

```bash
pip install tabpfn
pip install openpyxl
```

4. Update tabpfn_for_binary_classification_owndata.py with filepath and outcome column

5. Run the TabPFN classification script:

```bash
python tabpfn_for_binary_classification_owndata.py
```

M Chen 2026.08.06

