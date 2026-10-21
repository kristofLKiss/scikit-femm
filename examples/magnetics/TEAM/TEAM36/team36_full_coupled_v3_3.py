"""TEAM36 CLI; reusable implementation lives in scikit_femm.benchmarks.

python -m examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 --plots
python -m examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 --adaptive --plots --output results/wp8-team36

Default schedule: 0--10 s at 0.2 s, 10--70 s at 0.5 s. See
docs/refactor/wp7-team36.md for conventions; wp8-curie-remeshing.md documents
the opt-in moving thermal-front mesh and conservative accepted-state transfer.
"""

from scikit_femm.benchmarks.team36_run import main
from scikit_femm.benchmarks.team36_model import (
    Team36PaperModelA, Team36PaperModelB, Team36PaperThermalModel,
)


if __name__ == '__main__':
    main(defaults=dict(material='paper-a',properties='paper',mesh='quad',sizing='graded',
                       output='results/wp7-team36-paper-quad'))
