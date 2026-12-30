"""Compare available Arp2/3 and VPS26B cargo return with and without
DNAJC13 at fixed exposed WASH and SNX1-SNX6. Count one intact WASH
and one DNAJC13 per new complex, adding one nexin dimer in the bridge.
Transfer that dimer to the existing motor-loading carrier on handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dctn1 import nexin, carrier, held
from runs.contributions.l12_washc2a import exposed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WashCoordination(Component):
    source = (
        "O75165 PMID 24643499 RME-8 contacts FAM21 and SNX1, affects "
        "membrane exchange and tubule organization. Select exposed "
        "FAM21A WASH, assume sequential co-occupancy temporarily "
        "withholds it from Arp2/3. Hypothesize productive sorting "
        "via the shared SNX1-SNX6 route, with no specific Hsc70 "
        "reaction inferred. Match l12_dctn1 carrier encounters and "
        "release at 1/(U T) and 0.5/T. Hepatocyte 102000 copies/cell "
        "(PMID 35579278 EV2 Tab3 row 2549) cannot set endosomal U."
    )
    factor: Stock = reads_amount(U)
    wash: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * wash * factor,
                 per_cycle=[move(1, wash, docked), spend(1, factor)])
    depart = cycle(rate=off * docked, per_cycle=[move(1, docked, wash), form(1, factor)])
    link = cycle(rate=binding * docked * dimer,
                 per_cycle=[move(1, docked, bridge), spend(1, dimer)])
    unlink = cycle(rate=off * bridge, per_cycle=[move(1, bridge, docked), form(1, dimer)])
    handoff = cycle(rate=transfer * bridge * selected,
                    per_cycle=[move(1, selected, loaded), move(1, bridge, docked)], publish_extent=True)


free = cell.stock(cytosol, "available_dnajc13", U)
docked = cell.stock(cytosol, "wash_fam21a_rme8", U)
bridge = cell.stock(cytosol, "wash_rme8_snx1_snx6", U)
parts: tuple[Component, ...] = (
    WashCoordination(factor=free, wash=exposed, docked=docked, dimer=nexin,
                     bridge=bridge, selected=held, loaded=carrier),
    Access(pool=free).named("dnajc13_access"),
    Access(pool=docked).named("wash_rme8_access"),
    Access(pool=bridge).named("wash_rme8_snx_access"),
    synthesis(free, 0 * U / T, source="Optional mobile RME-8 supply."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime. Hepatocyte total half-lives "
                "79.095/73.047 h (PMID 29449567 Data 2 row 1277) cannot set T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, bridge)}


# DNAJC13 (UniProt O75165, GO:0071203) supplies the cytosol pool read by WashCoordination.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "DNAJC13", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
