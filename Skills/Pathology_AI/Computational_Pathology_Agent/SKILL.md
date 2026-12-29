<!--
# COPYRIGHT NOTICE
# This file is part of the "Universal AI Agentic Skills" project.
# Copyright (c) 2026 MD BABU MIA, PhD <md.babu.mia@mssm.edu>
# All Rights Reserved.
#
# This code is proprietary and confidential.
# Unauthorized copying of this file, via any medium is strictly prohibited.
#
# Provenance: Authenticated by MD BABU MIA

-->

---
name: computational-pathology-agent
description: Analyze Whole Slide Images (WSI) for digital pathology, including tissue segmentation and feature extraction.
keywords:
  - wsi
  - digital-pathology
  - deep-learning
  - resnet
  - openslide
measurable_outcome: Preprocess and extract tissue patches from a 1GB+ .svs slide within 15 minutes for downstream ML tasks.
license: MIT
metadata:
  author: MD BABU MIA, PhD
  version: "1.0.0"
compatibility:
  - system: python 3.9+
allowed-tools:
  - run_shell_command
  - read_file
  - write_file
---

# Computational Pathology Agent

**Version:** 1.0.0
**Author:** MD BABU MIA, PhD
**Date:** February 2026

## Overview
This agent specializes in the analysis of Whole Slide Images (WSIs) for digital pathology. It leverages Deep Learning models (ResNet, ViT, HoverNet) to perform segmentation, classification, and feature extraction from gigapixel histology images.

## Capabilities
1.  **WSI Handling:** Efficient reading/tiling of .svs, .ndpi, .tiff files (using OpenSlide/TiffSlide).
2.  **Tissue Segmentation:** Separation of tissue from background.
3.  **Patch Extraction:** Automated generation of patches for ML training/inference.
4.  **Nuclei Segmentation:** Integration with StarDist/HoverNet for cellular analysis.
5.  **Feature Extraction:** Generating feature vectors for slide-level clustering.
6.  **MMR/MSI Status Prediction:** Predict mismatch-repair (dMMR) status from colorectal cancer histopathology. Per Petäinen et al. (Comput Methods Programs Biomed, Jun 2026, PMID 41875848), leverage non-tumor regions and low-magnification whole-slide context — not only tumor tiles — to boost dMMR prediction accuracy.
7.  **Renal histology segmentation.** The published dual-branch method (PMID 43219674) trained two Segment Anything Model (SAM) adapters independently on PAS-stained biopsies. One used expert tubule masks and the other used leukocyte pseudo-labels derived from color and morphology.
    - Split patients into training, validation and test sets before tiling. At each annotation budget, compare supervised and semi-supervised SAM adaptation using identical expert labels per structure. Only the semi-supervised arm adds pseudo-labels from unlabeled training patches.
    - Audit a sample of pseudo-labels for missed cells and false positives with a pathologist. Exclude unreliable labels. On held-out patients, report Dice and IoU for tubule masks and cell-level precision, recall and F1 for leukocyte detection against independent expert annotations. Never use pseudo-labels as ground truth.
8.  **Breast cancer molecular subtype prediction.** Evaluate spatial graph convolution on whole-slide images (PMID 42956631). Report image-derived subtype probabilities separately from experimentally measured subtypes used as reference labels.
    - Record each tile’s center coordinates (x, y) in level-0 pixels. Within each slide, connect each tile to its *k* nearest neighbors by Euclidean distance and record *k*. Use graph convolutions to aggregate neighboring tile features, then pool the node embeddings to predict slide-level probabilities.
    - Compare against spatially independent attention pooling without coordinates or edges, using identical tile features and patient splits. Split patients before tiling so training, validation and test sets share no patients. Evaluate both models on held-out patients and an independent external domain, such as another hospital. Report discrimination and per-subtype calibration curves separately for each model and domain.
9.  **Controlled field-of-view evaluation of pathology foundation models.** Keep patient-level training, validation and test splits fixed across encoders and conditions (PMID 43118756).
    - Record physical tissue coverage (width × height in µm), native microns per pixel, tile dimensions in pixels, magnification and resizing transformations separately. For each resize, log the input and output dimensions and effective microns per pixel.
    - Compare encoders at the same tile centers in two experiments. First, match physical fields of view and vary resolution. Then match input pixel budgets and vary tissue coverage. Report held-out performance by tissue context in both experiments to distinguish resolution effects from the contribution of surrounding tissue.

## Usage
```python
from Skills.Pathology_AI.Computational_Pathology_Agent.wsi_analyzer import WSIAnalyzer

# Initialize
path_agent = WSIAnalyzer(slide_path="./data/biopsy_001.svs")

# Extract tissue patches
path_agent.extract_patches(patch_size=256, level=1)

# Analyze Nuclei (requires model weights)
# path_agent.segment_nuclei()
```

## Requirements
*   openslide-python
*   opencv-python
*   pytorch
*   scikit-image

## References
- Petäinen L, Väyrynen JP, Böhm J, Ruusuvuori P, Ahtiainen M. dMMR prediction from colorectal cancer histopathology: Leveraging non-tumor and low-magnification regions. Comput Methods Programs Biomed. 2026 Jun. https://pubmed.ncbi.nlm.nih.gov/41875848/
- Jeong H, Choi G, Cho H, Park NJ, Go H, Lee S. Dual-branch semi-supervised adaptation of segment anything model for renal tubule and leukocyte analysis. J Pathol Inform. 2027 Jan. https://pubmed.ncbi.nlm.nih.gov/43219674/
- Fernández-Martín C, Kiraz U, Janssen EAM, Naranjo V, Silva-Rodriguez J, et al. Spatial context-aware breast cancer molecular subtype prediction in whole-slide images using graph convolutional networks: Cross-domain evaluation. Comput Methods Programs Biomed. 2027 Jan. https://pubmed.ncbi.nlm.nih.gov/42956631/
- Su F. Resolution and tissue context across eight pathology foundation models: A controlled field-of-view study. Comput Biol Med. 2027 Jan 1. https://pubmed.ncbi.nlm.nih.gov/43118756/

<!-- AUTHOR_SIGNATURE: 9a7f3c2e-MD-BABU-MIA-2026-MSSM-SECURE -->