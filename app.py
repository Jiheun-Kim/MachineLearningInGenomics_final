from pathlib import Path

import joblib
import streamlit as st


@st.cache_resource
def load_artifact():
    return joblib.load(Path(__file__).resolve().parent / "model.joblib")


def main():
    st.title("Promoter predictor")
    artifact = load_artifact()
    pipeline = artifact["pipeline"]
    threshold = float(artifact["threshold"])
    metrics = artifact["evaluation_metrics"]
    counts = artifact["evaluation_class_counts"]

    st.caption("Model evaluated on Synechococcus elongatus PCC 7942.")
    st.sidebar.caption(
        f"Model: {artifact['config']['Feature set']} / {artifact['config']['Model']}"
    )
    st.sidebar.caption(
        f"Provided-test AP: {metrics['AP']:.4f}; MCC: {metrics['MCC']:.4f}; "
        f"F1: {metrics['F1']:.4f}."
    )
    st.sidebar.caption(
        f"Test positives: {counts['positive']}; negatives: {counts['negative']}. "
        f"Threshold: {threshold:.2f}, selected using training OOF MCC."
    )
    st.sidebar.caption("The provided test has been used during project development.")
    st.caption("TSS alignment is unverified; cross-species performance is not established.")

    raw_sequence = st.text_area("Paste one 81 bp DNA sequence without a FASTA header")
    if st.button("Predict"):
        sequence = "".join(raw_sequence.split()).upper()
        if len(sequence) != artifact["sequence_length"]:
            st.error(f"Enter exactly {artifact['sequence_length']} bases.")
            return
        if any(base not in artifact["allowed_bases"] for base in sequence):
            st.error("Use A, C, G and T only; remove any FASTA header.")
            return

        positive_column = list(pipeline.classes_).index(artifact["positive_label"])
        probability = float(pipeline.predict_proba([sequence])[0, positive_column])
        st.metric("Promoter probability", f"{probability:.3f}")
        st.progress(probability)
        if probability >= threshold:
            st.success(f"Predicted promoter at threshold {threshold:.2f}.")
        else:
            st.info(f"Predicted non-promoter at threshold {threshold:.2f}.")


if __name__ == "__main__":
    main()
