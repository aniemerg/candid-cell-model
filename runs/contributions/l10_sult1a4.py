"""A dopamine-sulfating cohort competes with COMT and VMAT1.

Use only the dopamine interpretation of the VMAT1 pulse. Compare
granule delivery and cholesterol sulfation at equal cytosolic PAPS.
Count either dopamine sulfate as one dopamine and one transferred sulfate.
At equal NET import, noradrenaline can enter the same sulfating
cohort instead of MAOA. Track both catecholamine families separately.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_net import internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sult2b1 import pap, paps
from runs.contributions.l11_vmat1 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DopamineSulfation(Component):
    source = (
        "P0DMN0 RHEA:67880 and MAR12001 RHEA:67885. PMID 15358107 duplicated human SULT1A3/4 "
        "loci. Borrow apparent Km values without inferring locus-specific "
        "activity or doubling expression. Human SULT1A3 PMID 17548063 "
        "3-O and 4-O apparent Km 2.59 and 2.21 micromolar, Vmax "
        "344 and 45.4 nmol per minute per mg. Normalize to combined "
        "capacity, using the same Dopamine scale as "
        "l07_comt scale 3.1 micromolar/U and PAPS 0.19 micromolar at "
        "PAPST1 scale 1 micromolar/U. Assume independent saturation, "
        "COMT-like 1/T turnover and buffered protons. Total PAP feeds BPNT1."
    )
    enzyme: Stock = reads_amount(U)
    dopamine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    minor: Stock = reads_amount(U)
    # MAR08094, human SULT1A3 PMC5899928 Table 4. Apparent NE Km
    # 10.65 micromolar at the same 3.1 micromolar/U intracellular
    # catecholamine scale. Assume equal total turnover and competitive
    # occupancy, using the dominant dopamine Km for cross competition.
    noradrenaline: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    _ne = noradrenaline / ((10.65 / 3.1) * U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * donor / (0.19 * U + donor)
    transfer = cycle(rate=_capacity * (344 / 389.4) * dopamine / ((2.59 / 3.1) * U * (1 + _ne) + dopamine),
                     per_cycle=[move(1, dopamine, sulfate), move(1, donor, spent)],
                     publish_extent=True)
    conjugate_ne = cycle(
        rate=_capacity * _ne / (1 + _ne + dopamine / ((2.59 / 3.1) * U)),
        per_cycle=[move(1, noradrenaline, conjugate), move(1, donor, spent)], publish_extent=True,
    )
    transfer_four = cycle(
        rate=_capacity * (45.4 / 389.4) * dopamine / ((2.21 / 3.1) * U * (1 + _ne) + dopamine),
        per_cycle=[move(1, dopamine, minor), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_sult1a4", U)
sulfate = cell.stock(cytosol, "dopamine_3_o_sulfate", U)
minor = cell.stock(cytosol, "dopamine_4_o_sulfate", U)
conjugate = cell.stock(cytosol, "noradrenaline_sulfate", U)
reaction = DopamineSulfation(enzyme=active, dopamine=cargo, donor=paps, sulfate=sulfate, minor=minor, spent=pap,
                             noradrenaline=internal, conjugate=conjugate)
# SULT1A4 forms a 2-chain enzyme. Mature SULT1A4 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
sult1a4_assembly = homomer(
    "SULT1A4", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P0DMN0 (SULT1A4), RHEA:12164, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=internal).named("cytosolic_noradrenaline_access"),
    synthesis(sult1a4_assembly.chain, 0 * U / T, source="Optional catecholamine context only."),
    degradation(active, 0.05 / T, source="Borrow SULT2B1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, sulfate: 0 * U, minor: 0 * U, conjugate: 0 * U}
parts = (*parts, *sult1a4_assembly.parts)
start.update(sult1a4_assembly.start)
