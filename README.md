# Promoter predictor

Use Python 3.11. Install: python -m pip install -r requirements.txt

Run from this folder: python -m streamlit run app.py

Paste one 81 bp DNA sequence. Whitespace and lowercase are normalized; invalid length or characters are rejected.

Keep app.py, model.joblib, both preprocessing modules, model_card.json and requirements.txt together.

Training data: the course S. elongatus promoter project, 20_train.csv. Labels are promoter=1 and negative=0.

See model_card.md for metrics, threshold, class counts and limits. Dataset files are not part of this package.

Streamlit Community Cloud: select the intended repository, this app.py and Python 3.11.
