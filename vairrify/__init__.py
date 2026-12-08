"""vAIRRify: audit a repertoire dataset for technical and biological variation a model could use as a shortcut.

Every analysis uses the features chosen at load (one feature block, or several side by side);
each step returns a result table and `plots` draws it.

    import vairrify as vf
    vf.feature_blocks()                                                                  # available feature blocks
    reps = vf.load(path, locus="TRB", features="V genes")                                # Stage 1: prepare data
    qc = reps.qc()                                                                       # Stage 1: QC
    design = reps.design(label=..., batch=..., covariates=[...], exclude=qc.failed)      # Stage 2: study design
    design.balance(); design.pca(); design.variance()                                    # Stage 3a: unsupervised
    base = design.baseline(); design.within_batch(base); design.shap(base)               # Stage 3b: supervised
"""

from . import plots
from .design import StudyDesign
from .features import FEATURE_BLOCKS, FeatureBlock, feature_blocks
from .repertoires import Repertoires
from .results import save

load = Repertoires.load

__all__ = ["FEATURE_BLOCKS", "FeatureBlock", "Repertoires", "StudyDesign", "feature_blocks", "load", "plots", "save"]
