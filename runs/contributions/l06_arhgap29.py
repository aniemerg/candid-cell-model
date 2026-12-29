"""Q52LW3. At matched membrane RhoA-GTP and ARHGAP29 supply vary
membrane RAP1A-GTP and compare RhoA-GTP left for ROCK2 and DIAPH1
with RAP1A-GTP left for KRIT1. Cytosolic ARHGAP29 travels with Radil,
whose PDZ domain holds the GAP and whose RA domain reads RAP1-GTP.
Each docked unit keeps one RAP1A with its GTP and one GAP. The GAP
is retained through every RhoA reset, which returns one RhoA-GDP and
one phosphate. Spreading epithelial or endothelial barrier context.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l05_rap1a import active as rap_gtp, idle as rap_gdp
from runs.contributions.l06_dlc1 import LocalHydrolysis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RapDocking(Component):
    source = (
        "PMID 23209302 (Radil PDZ domain binds ARHGAP29, GO:0030165 "
        "IDA). PMID 25963656 (human endothelial cells) Rap1 moves a "
        "Radil-ARHGAP29 complex to the plasma membrane, and Rasip1 "
        "arrives independently. No rate is measured there. Assumed: "
        "Radil and Rasip1 are not limiting and are folded into the "
        "cytosolic GAP cohort and the docked activity. One RAP1A-GTP "
        "per docked unit. Borrowed from l05_rap1a: unit 1/(U T) "
        "encounter and 0.5/T GTP hydrolysis, which here ends the dock "
        "and returns the GAP to the cytosol. Assumed 2 T residence "
        "for release with GTP intact. PTPL1 PDZ4 also binds this GAP "
        "(PMID 9305890) with no consequence assigned, so it is left "
        "out and not set to zero. Primary human hepatocytes hold "
        "about 6800 total copies per cell (PMID 35579278, EV2 row "
        "6069), which does not set U or the Radil-bound share."
    )
    gap: Stock = reads_amount(U)
    rap: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * gap * rap,
                 per_cycle=[move(1, rap, docked), spend(1, gap)], publish_extent=True)
    undock = cycle(rate=escape * docked, per_cycle=[move(1, docked, rap), form(1, gap)])
    expire = cycle(rate=hydrolysis * docked,
                   per_cycle=[move(1, docked, spent), form(1, gap), form(1, pi)], publish_extent=True)


class DockedRhoReset(LocalHydrolysis):
    source = (
        "UniProt Q52LW3 and PMID 9305890 (GAP activity toward Rho in "
        "vitro, weaker toward Rac1 and Cdc42, which are excluded). "
        "PMID 23798437 and 25963656 place the Rho inhibition "
        "downstream of Rap1. Only the docked cohort reaches membrane "
        "RhoA-GTP. Borrowed ARHGAP18 1/(U T) dilute coefficient, "
        "water buffered. Cytosolic GAP is given no access, an "
        "assumed limit of the translocation result."
    )


# Owned here: the cytosolic and the docked GAP. RAP1A, RhoA and
# phosphate keep their owners and their policies (active_rap1a_access,
# rhoa_gtp_access and the l02_arhgap18 membrane share).
free = cell.stock(cytosol, "cytosolic_radil_arhgap29", U)
docked = cell.stock(cytosol, "rap1a_gtp_radil_arhgap29", U)
parts: tuple[Component, ...] = (
    RapDocking(gap=free, rap=rap_gtp, docked=docked, spent=rap_gdp,
               pi=phosphate_c).named("l06_arhgap29_rap1a_docking"),
    DockedRhoReset(local=docked, loaded=signal, resting=membrane,
                   pi=phosphate_c).named("l06_arhgap29_rhoa_reset"),
    Access(pool=free).named("l06_arhgap29_cytosolic_access"),
    Access(pool=docked).named("l06_arhgap29_docked_access"),
    synthesis(free, 0 * U / T, source="Optional ARHGAP29 supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Borrow free ARHGAP18 lifetime 10 T. Docked GAP is protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}
