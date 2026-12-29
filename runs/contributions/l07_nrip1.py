"""NRIP1 competes for SUMO1 donors with ER and RORA modification.

R-HSA-4086036, PMID 18211901. Resolve two reversible SUMO1 sites
in the soluble corepressor fraction, separate from NRIP1 already
allocated with PGC-1α in l07_arntl. Both PIAS alternatives can act
at either site. Track doubly tagged corepressor availability. Do not
map estrogen reporter repression directly to endogenous TFF1 given
lack of an expression difference in Cancer Res 74 (2014) 5469.
Only shared donor competition links this route to ESR1 licensing.

Compare 0 and 0.5 U NRIP1 at matched charged UBC9. Monitor ESR1
license extent and RORA tagging alongside NRIP1 dual occupancy.
Each single state can receive one more tag or return mature SUMO1.
Sum both singles plus twice double for bound tags. Total NRIP1 is
constant. Released SUMO1 requires UBA2 before reutilization.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_pias4 import VhlSumoylation
from runs.contributions.l10_nr5a1 import pias3
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_senp import senp1
from runs.nuclear_inventory import cell, nucleus


class NripTag(VhlSumoylation):
    source = "PMID 18211901. Borrow PIAS1 1/(U² T) transfer for each site and paralog."


class NripEdit(Sin3aReset):
    source = "Assume generic SENP1 editing at SAFB1 scale 1/(U T), protease identity uncertain."


bare, rd3, rd4, double = (
    cell.stock(nucleus, f"nrip1_{state}", U)
    for state in ("soluble", "sumo1_k756", "sumo1_k1154", "two_sumo1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bare, rd3, rd4, double)}
edges = ((bare, rd3), (bare, rd4), (rd3, double), (rd4, double))
parts: tuple[Component, ...] = (
    *(NripTag(ligase=ligase, donor=charged, discharged=free, client=x, modified=y)
      .named(f"nrip1_pias{n}_{i}") for n, ligase in ((1, pias1), (3, pias3))
      for i, (x, y) in enumerate(edges)),
    *(NripEdit(protease=senp1, tagged=y, plain=x, sumo=released)
      .named(f"nrip1_edit_{i}") for i, (x, y) in enumerate(edges)),
    *(RemodelerAccess(pool=s).named(f"nrip1_access_{i}") for i, s in enumerate(start)),
)
