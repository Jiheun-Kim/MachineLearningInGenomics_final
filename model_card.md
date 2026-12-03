# Promoter predictor

Organism: Synechococcus elongatus PCC 7942. Input: one 81 bp uppercase A/C/G/T sequence.

Configuration: {"Feature set": "Base + PseDNC", "Model": "Gradient boosting", "Selected features": 256, "Class weight": "balanced", "Pipeline parameters": {"clf__learning_rate": 0.05, "clf__n_estimators": 400, "clf__max_depth": 4, "clf__min_samples_leaf": 10}}

Selection: Confirmed Base + PseDNC / Gradient boosting with 256 selected features and {'clf__learning_rate': 0.05, 'clf__n_estimators': 400, 'clf__max_depth': 4, 'clf__min_samples_leaf': 10}. Validation AP = 0.7778 (SD 0.0139); gap = 0.2052. It has the highest mean AP among the measured final candidates. Repeated selection on these folds can make this score optimistic; the fitting gap remains a limitation.

Threshold: 0.6; criterion: training OOF MCC.

Provided-test metrics: {"AP": 0.7917784695744321, "PR-AUC (trapezoid)": 0.791396918698447, "ROC-AUC": 0.8583760877219456, "Precision": 0.7668161434977578, "Recall": 0.6063829787234043, "F1": 0.6772277227722773, "MCC": 0.550156875951342}

Test class counts: {"positive": 282, "negative": 564}. The test has exploration history.

Training source: 20_train.csv; seed: 0.

Data provenance: {"source": "Course-provided S. elongatus dataset 20; Hands_On_Project_Briefing.pdf", "source_url": "https://works.do/FT8b1Gw", "original_acquisition_date": "Not recorded", "recorded_utc": "2026-12-03T20:49:07.918579+00:00", "train_sha256": "845b7222385fe7d52077b57792012930e277f485149eac8ec3b912279bb647ae", "test_sha256": "c2870babd21ad1417bf3b00ce869e746fb1b4b383161ade8817b3d6e46e622b4", "filters": "drop_duplicates(subset='text') on train; supplied test retained", "sequence_checks": "81 bp; uppercase A/C/G/T; missing and empty sequences checked", "split": "Supplied train/test; stratified 5-fold training CV; no homology grouping"}

Limits: unverified TSS alignment; no homology-group separation; cross-species performance is not established.
