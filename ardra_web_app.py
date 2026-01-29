
import streamlit as st
from Bio import SeqIO
import pandas as pd
import matplotlib.pyplot as plt
from io import StringIO, BytesIO
from scipy.cluster.hierarchy import linkage, dendrogram

st.set_page_config(page_title="ARDRA Web App", layout="centered")
st.title("ARDRA In Silico Analysis Web App")

# ---------------------- Upload Sequences ----------------------
uploaded_file = st.file_uploader("Upload FASTA sequences", type=["fasta", "fa"])
enzyme_input = st.text_input("Enter Restriction Enzyme Sites (comma-separated, e.g., GAATTC,GGATCC)")

# ---------------------- Core Functions ----------------------
def digest_sequence(sequence, enzyme_sites):
    """Perform in silico digestion and return fragment sizes sorted largest to smallest"""
    cuts = [0]
    for site in enzyme_sites:
        idx = sequence.find(site)
        while idx != -1:
            cuts.append(idx)
            idx = sequence.find(site, idx + 1)
    cuts.append(len(sequence))
    cuts.sort()
    fragments = [cuts[i+1]-cuts[i] for i in range(len(cuts)-1)]
    return sorted(fragments, reverse=True)

def simulate_gel(fragments_dict):
    """Simulate virtual gel electrophoresis"""
    plt.figure(figsize=(8,6))
    y_pos = 1
    for seq_id, frags in fragments_dict.items():
        for f in frags:
            plt.plot([y_pos, y_pos], [0, f], linewidth=5)
        y_pos += 2
    plt.xlabel("Sample")
    plt.ylabel("Fragment Size (bp)")
    plt.title("ARDRA Virtual Gel Simulation")
    buf = BytesIO()
    plt.savefig(buf, format="png")
    buf.seek(0)
    st.image(buf, caption="Virtual Gel Simulation", use_column_width=True)
    plt.close()
    return buf

def phylogenetic_tree(fragments_dict):
    """Create a dendrogram from fragment patterns"""
    df = pd.DataFrame(dict([(k,pd.Series(v)) for k,v in fragments_dict.items()])).fillna(0)
    linkage_matrix = linkage(df.T, method='ward')
    plt.figure(figsize=(10,6))
    dendrogram(linkage_matrix, labels=df.columns)
    plt.title("Phylogenetic Tree Based on Fragment Patterns")
    plt.xlabel("Samples")
    plt.ylabel("Distance")
    buf = BytesIO()
    plt.savefig(buf, format="png")
    buf.seek(0)
    st.image(buf, caption="Phylogenetic Tree", use_column_width=True)
    plt.close()
    return buf

# ---------------------- Run ARDRA Analysis ----------------------
if uploaded_file and enzyme_input:
    enzyme_sites = [e.strip().upper() for e in enzyme_input.split(',')]
    fasta_io = StringIO(uploaded_file.getvalue().decode())
    sequences = {rec.id:str(rec.seq) for rec in SeqIO.parse(fasta_io, "fasta")}
    
    results = {seq_id:digest_sequence(seq, enzyme_sites) for seq_id, seq in sequences.items()}
    
    st.subheader("Fragment Sizes (bp)")
    df = pd.DataFrame(dict([(k,pd.Series(v)) for k,v in results.items()]))
    st.dataframe(df)
    
    # Simulate virtual gel
    if st.button("Simulate Virtual Gel"):
        gel_buf = simulate_gel(results)
        st.download_button("Download Gel Image", gel_buf, file_name="ARDRA_virtual_gel.png", mime="image/png")
    
    # Phylogenetic tree
    if st.button("Generate Phylogenetic Tree"):
        tree_buf = phylogenetic_tree(results)
        st.download_button("Download Tree Image", tree_buf, file_name="ARDRA_phylo_tree.png", mime="image/png")
    
    # Download CSV of fragment sizes
    csv_buf = df.to_csv(index=False).encode()
    st.download_button("Download Fragment Sizes CSV", csv_buf, file_name="ARDRA_results.csv", mime="text/csv")

