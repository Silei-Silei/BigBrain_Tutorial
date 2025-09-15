# BigBrain Tutorials

This repository contains a set of tutorials for the **BigBrain** workshop, illustrating common workflows for working with BigMac datasets including preprocessing, visualization, registration, and analysis.

---

## 🔍 What’s Inside

Each tutorial is delivered as a Jupyter notebook, covering items such as:

- Loading and visualizing BigMac dMRI volumes and microscopy
- Basic preprocessing (resampling) 
- Registration of data to standard brain atlases  
- Performing structure-specific analyses (e.g. laminar profiling, segmentation overlays)  
- Constructing joint modeling of dMRI and microscopy

---

## ⚙️ Environment & Requirements

- **Python** ≥ 3.8  
- Recommended packages: `numpy`, `scipy`, `matplotlib`, `nibabel`, `scikit-image`, `scipy`, `jupyterlab`  
- Optional extras for certain tutorials: `ants` (ANTsPy), `torch` (if deep learning modules included), `scikit-learn`  
- BigMac dataset access (download or mount) required 

---

## 🚀 How to Use

1. Clone the repository:
   ```bash
   git clone https://git.fmrib.ox.ac.uk/srq306/bigbrain_tutorials.git
   ```
2. Install environment:
   ```bash
   cd bigbrain_tutorials
   pip install -r requirements.txt
   ```
3. Launch Jupyter:
   ```bash
   jupyter lab
   ```
4. Open the notebook of interest and follow the step-by-step instructions.

---

## 📁 Repository Structure

- `JupyterNotebook/` — Jupyter notebooks for each tutorial  
- `Exploring-BigMac-Data/` — small test data  

---

## 🎯 Intended Audience & Usage

These tutorials are suited for:

- New users of the BigMac dataset  
- Researchers interested in learning workflows for brain anatomy, histology, and computational neuroimaging  
- Educators and students seeking reproducible analysis pipelines



## 📬 Contact

If you have questions, issues, or suggestions, please open an issue in the repo or contact the silei.zhu@ndcn.ox.ac.uk


