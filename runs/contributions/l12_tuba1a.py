"""Q71U36 neuronal growth pulse. PMID 18199681 supports CCT-dependent
TUBA1A folding and tubulin cofactor transfer. Keep this nascent chain
pulse separate from generic alpha input. Use shared CCT, GTP-loaded
beta and cofactor capacity. Pool TBCB handoff with dimer release.

PMID 34996871 supports alpha completion of the preceding beta GTPase
site. Borrow l12_tuba1b cap dynamics without inferring isoform-specific
kinetics. Mature GDP lattice feeds mixed motor tracks including KIF5C.
The mixed pool loses nucleotide identity, so stop explicit nucleotide
accounting there. Per newly assembled dimer count one GTP on each
chain plus one cofactor turnover. Count one phosphate per buried
interface hydrolyzed and two dimers per terminal pair. Compare motor
delivery at fixed end number with limiting versus abundant beta.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tuba1b import LatticeMaturation
from runs.contributions.l12_tubulin_cct import HeterodimerRelease, beta, folding, sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


alpha = folding("tuba1a")
dimer, tip, pair = (
    cell.stock(cytosol, "tuba1a_gtp_" + state, U)
    for state in ("soluble_dimer", "terminal_dimer", "terminal_pair")
)
parts: tuple[Component, ...] = (
    alpha,
    HeterodimerRelease(sites=sites, alpha=alpha.intermediate, beta=beta.intermediate,
                       gtp=gtp, gdp=gdp, pi=phosphate_c, dimer=dimer).named("tuba1a_assembly"),
    LatticeMaturation(dimer=dimer, tip=tip, interface=pair, mature=polymer,
                      pi=phosphate_c).named("tuba1a_track_growth"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (alpha.chain, alpha.waiting, alpha.closed, alpha.intermediate,
                               dimer, tip, pair)
}
