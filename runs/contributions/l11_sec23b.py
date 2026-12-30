"""Starvation pulse. Compare PCSK9 delivery and LC3 lipidation at fixed
SAR1A supply. Loaded holds one marked SEC23B, SEC24A, SAR1A-GTP and
ERGIC PE tracer. Uncoating returns the coat and moves one PE to the
accessible phagophore pool. Keep one phosphate on recycled SEC23B.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_pi3p import surface
from runs.contributions.l09_phagophore import lipid
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_sar1a import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StarvationCoat(Component):
    source = (
        "PMID 30596474 nutrient deprivation, ULK1 marks SEC23B S186, "
        "protecting it from FBXW5 and favoring SEC24A/B at ERGIC. "
        "Choose A, assume rapid recruitment from the ER face and "
        "one dedicated inner coat pair outside bulk COPII capacity. "
        "Use ER-accessible SAR1A-GTP, outer coat permissive. One "
        "tracer PE per carrier represents a lipidation substrate, "
        "not vesicle composition. Match 1/T unit-input phosphorylation "
        "and SAR1A loading and GAP-assisted uncoating rates. Assume "
        "rapid delivery after hydrolysis, water buffered."
    )
    kinase: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assembly = parameter(0.9 / (U * U * U * T), nonnegative=True)
    release = parameter(1.6 / T, nonnegative=True)
    protect = cycle(rate=transfer * kinase * subunit * atp,
                    per_cycle=[move(1, subunit, marked), move(1, atp, adp)], publish_extent=True)
    package = cycle(rate=assembly * marked * partner * switch * donor,
                    per_cycle=[move(1, donor, loaded), spend(1, marked), spend(1, partner), spend(1, switch)])
    uncoat = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, target), form(1, resting), form(1, pi),
                              form(1, marked), form(1, partner)], publish_extent=True)


subunit, marked, partner, donor, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_sec23b", "sec23b_ps186", "ergic_available_sec24a", "ergic_pe_tracer",
        "ergic_sec23b_ps186_sec24a_sar1a_pe",
    )
)
parts: tuple[Component, ...] = (
    StarvationCoat(kinase=surface, subunit=subunit, marked=marked, partner=partner, atp=atp_c, adp=adp_c,
                   switch=active, resting=resting, donor=donor, loaded=loaded, target=lipid, pi=phosphate_c),
    Access(pool=active).named("sar1a_export_or_autophagy"),
    Access(pool=subunit).named("sec23b_loss_or_protection"),
    synthesis(subunit, 0 * U / T, source="Optional SEC23B pulse with stable SEC24A."),
    degradation(subunit, 0.1 / T, source="Effective FBXW5-dependent loss at SAR1A lifetime scale, marked protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# SEC23B (UniProt Q15437, GO:0005096) supplies the cytosol pool read by StarvationCoat.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_sec23b = measured_lifetime("SEC23B", subunit)
parts = life_sec23b.renew(parts)
start.update(life_sec23b.start)
expression_birth = expression_sources.replace_supply(
    parts, "SEC23B", life_sec23b.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
