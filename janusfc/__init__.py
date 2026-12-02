"""janusfc — fixed-core constrained JANUS for SAM molecular design.

Four layers (see docs/workflow.md):

    L1 constraint  janusfc.filter      core registry + whitelist + hard bans
    L2 scoring     janusfc.scorers     surrogate stack (or a model-free table)
    L3 search      janusfc.runner      GA round;   seed_design/ builds the seeds
    L4 validation  scripts/            xTB -> Gaussian DFT gate

The one-line version: the filter decides *what is chemistry*, the fitness decides
*what is promising*, and only DFT decides *what is true*.
"""

__version__ = "0.1.0"

from janusfc import alphabet, config, filter, rank, seeds, symmetry  # noqa: F401

__all__ = ["__version__", "alphabet", "config", "filter", "rank", "seeds", "symmetry"]
