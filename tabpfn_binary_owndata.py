"""
TabPFN - use case template
"""

import pandas as pd

from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.model_selection import train_test_split

from tabpfn import TabPFNClassifier

# Load Excel data
file_path = "IO-worksheet.xlsx"
sheet_name = "TV-i"

df = pd.read_excel(file_path, sheet_name=sheet_name)

# Patient IDs (column A)
patient_ids = df.iloc[:, 0]

# Outcome column 
y = df["PDL1"]

# Feature columns Q onwards
X = df.iloc[:, 16:]

# Remove rows with missing outcome
valid = y.notna()

X = X.loc[valid]
y = y.loc[valid]
patient_ids = patient_ids.loc[valid]

# Convert categorical variables if present
X = pd.get_dummies(X)

# Train/test split
X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.33,
    random_state=42,
    stratify=y
)

# Initialize classifier
clf = TabPFNClassifier()

# Train model
clf.fit(X_train, y_train)

# Predict probabilities
prediction_probabilities = clf.predict_proba(X_test)

# ROC AUC
print("ROC AUC:", roc_auc_score(y_test, prediction_probabilities[:, 1]))

# Predict labels
predictions = clf.predict(X_test)

# Accuracy
print("Accuracy:", accuracy_score(y_test, predictions))
