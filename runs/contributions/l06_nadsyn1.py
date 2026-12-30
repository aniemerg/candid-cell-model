"""Add a deamido-NAD pulse during SNAT1 uptake at matched triose supply.
Compare GAPDH oxidation and QARS1 charging with and without NADSYN1.
Each synthesis extent adds one to the NAD(H) pool before other sources
and sinks, consuming one NaAD and releasing one AMP, PPi and glutamate.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NadAmidation(Component):
    source = (
        "Q6IA69 GO:0003952 RHEA:24384, human UniProt Q6IA69. Forward "
        "coupled reaction only, water and protons buffered. Assume independent "
        "saturation at 1 U per substrate and 1/T turnover, giving 1/8 U/T "
        "for unit inputs. No basal uncoupled glutamine hydrolysis assumed."
    )
    active: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # NADSYN1 Q6IA69, human apparent Km 1.44 mM for glutamine, PMID 12547821.
    # Assume 1000 micromolar per U for glutamine. Replace the assumed midpoint and retain the limiting rate.
    apparent_nadsyn1_donor = parameter(1.44 * U, within=(1e-8, 100000))
    # NADSYN1 Q6IA69, human apparent Km 0.089 mM for ATP, PMID 12547821.
    # Assume 1000 micromolar per U for atp. Replace the assumed midpoint and retain the limiting rate.
    apparent_nadsyn1_atp = parameter(0.089 * U, within=(1e-8, 100000))
    amidate = cycle(
        rate=turnover * active * precursor / (1 * U + precursor) * donor / (apparent_nadsyn1_donor + donor) * atp / (apparent_nadsyn1_atp + atp),
        per_cycle=[move(1, precursor, product), move(1, donor, spent),
                   spend(1, atp), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nadsyn1", U)
naad = cell.stock(cytosol, "deamido_nad", U)
# NADSYN1 forms a 6-chain enzyme. Mature NADSYN1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nadsyn1_assembly = homomer(
    "NADSYN1", cytosol, active, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q6IA69 (NADSYN1), RHEA:24384. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    NadAmidation(active=active, precursor=naad, product=nad, donor=glutamine,
                 spent=glutamate, atp=atp_c, amp=amp, ppi=ppi),
    synthesis(nadsyn1_assembly.chain, 0.05 * U / T, source="Assume delivery balancing one active U."),
    degradation(active, 0.05 / T, source="Borrow GAPDH illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, naad: 0 * U}


# NADSYN1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "NADSYN1", nadsyn1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *nadsyn1_assembly.parts)
start.update(nadsyn1_assembly.start)
