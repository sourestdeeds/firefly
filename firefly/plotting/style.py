"""
Matplotlib and seaborn settings, applied when Firefly is imported.
"""
import matplotlib as mpl
import seaborn as sns
from matplotlib import pyplot as plt  # noqa: F401

mpl.rcParams['figure.dpi'] = 300

sns.set_theme(style="whitegrid")
sns.set_context('paper')
sns.set_palette('deep')
