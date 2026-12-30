"""Human-GEM MAR00055, Q9NTJ4. Test an explicit short cytosolic input.

The two alpha-linked branches can be removed without cleaving the
beta-linked core. Use one illustrative order as in the lysosomal
MAN2B route, with independent cytosolic stocks. PMC2132453 describes
a Man5GlcNAc transport intermediate in HepG2. Do not assign all
ENGASE high-mannose chains to this shorter Man3 substrate; l09_man2c1_man9
adds the Man9 to Man5 reaction on that pool (R-HSA-6799545) and shares this
enzyme, so its substrate appears in the denominator below. Keep the
residual disaccharide outside the lysosome absent a transport step.

Human HK1 P19367 accepts free D-mannose. Supply cytosolic Man6P
for MPI and phosphomannomutase, never GDP-mannose directly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_engase import gn1
from runs.contributions.l10_agl import f6p, g6p, hk1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mpi import six
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicMannoseRelease(Component):
    source = (
        "Compete both free glycans with equal assumed 1 U midpoints "
        "at 1/T turnover as for other glycosidases. Water buffered. "
        "Unresolved input origin and no link-specific rate ranking."
    )
    enzyme: Stock = reads_amount(U)
    # The free high-mannose GlcNAc1 glycan competes for the same enzyme.
    rival: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * enzyme / (half + three + two + rival)
    first = cycle(rate=_rate * three, per_cycle=[move(1, three, two), form(1, sugar)], publish_extent=True)
    second = cycle(rate=_rate * two, per_cycle=[move(1, two, one), form(1, sugar)], publish_extent=True)


class MannoseTrapping(Component):
    source = "Adopt l10_agl HK1 dilute hexose approximation and G6P feedback. Assume trace mannose."
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    glucose_p: Stock = reads_amount(U)
    isomer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    _feedback = inhibition * (glucose_p + (10.8 / 160) * isomer) * (1 * U + 0.5 * pi) / (1 * U + pi)
    trap = cycle(rate=2 * activity * active * sugar * donor / (1 + donor / (1 * U) + _feedback),
                 per_cycle=[move(1, sugar, product), move(1, donor, released)], publish_extent=True)


active, three, two, one, sugar = states = tuple(cell.stock(cytosol, name, U) for name in (
    "active_man2c1", "branched_man3glcnac", "alpha16_man2glcnac", "beta14_manglcnac", "free_d_mannose",
))
parts: tuple[Component, ...] = (
    CytosolicMannoseRelease(enzyme=active, rival=gn1, three=three, two=two, one=one, sugar=sugar),
    MannoseTrapping(active=hk1, sugar=sugar, product=six, glucose_p=g6p, isomer=f6p,
                    pi=phosphate_c, donor=atp_c, released=adp_c),
    synthesis(active, 0.05 * U / T, source="Assume steady 1 U hydrolase."),
    degradation(active, 0.05 / T, source="Borrow 20 T illustrative lifetime."),
)
# Compare MPI supply across short glycan pulses. Free sugar plus
# cumulative HK1 mannose trapping equals two + 2 one from pure three.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[active] = 1 * U


# MAN2C1 (UniProt Q9NTJ4, GO:0004559) supplies the cytosol pool read by
# CytosolicMannoseRelease.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MAN2C1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
