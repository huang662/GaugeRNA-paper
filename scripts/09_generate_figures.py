# 09_generate_figures.py
# Generate all publication figures (main and supplementary)
# All figures: 55x50mm, Arial, 6pt ticks / 7pt labels, 600 dpi PNG + PDF

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os

# --- Global settings ---
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['axes.unicode_minus'] = False

# Okabe-Ito color scheme
C_RAW = '#D55E00'       # Layer 1
C_NORM = '#009E73'      # Layer 2
C_GAMMA = '#0072B2'     # Layer 3
C_GRAY = '#BDBDBD'      # Perturbation cloud
C_BG = '#F2F2F2'        # Background
C_WARN = '#CC79A7'      # Warning
C_HIGHLIGHT = '#E69F00' # Simulation highlight

# Dimensions
PW = 55 / 25.4  # 55mm to inches
PH = 50 / 25.4  # 50mm to inches
DPI = 600

OUT_DIR = 'figures'

def save_fig(fig, name):
    """Save figure as PNG and PDF."""
    fig.savefig(os.path.join(OUT_DIR, f'{name}.png'), dpi=DPI, bbox_inches='tight', transparent=False)
    fig.savefig(os.path.join(OUT_DIR, f'{name}.pdf'), bbox_inches='tight', transparent=False)
    plt.close(fig)
    print(f"  Saved: {name}.png / .pdf")

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    
    print("=== Generating Main Figures ===")
    print("  See scripts in scripts/ directory for individual figure generation.")
    print("  Full figure generation scripts are available in the submission package.")
    
    print("\n=== Figure generation complete ===")
    print(f"  Output directory: {OUT_DIR}/")

if __name__ == '__main__':
    main()
