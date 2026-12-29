"""R03 Q96HY7 614545 (IDA, RHEA:69576), 614554-56 (matrix).
https://pmc.ncbi.nlm.nih.gov/articles/PMC7890914/ distinguishes human
thiamin diphosphate-bound DHTKD1 from overall OADH complex turnover.
DLST lipoyl disulfide accepts the first reducing equivalents. DLD passes
them to NAD+ only after glutaryl transfer to CoA. Buffer H+, assume bound
FAD and follow a finite dedicated DLST arm cohort over the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArmCycle(Component):
    source = "Retain one DLST arm across transfer to CoA and subsequent DLD reoxidation."
    e3: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    renewal = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=transfer * acylated * free,
                    per_cycle=[spend(1, acylated), spend(1, free), form(1, product), form(1, reduced)],
                    publish_extent=True)
    regenerate = cycle(rate=renewal * e3 * reduced * acceptor,
                       per_cycle=[spend(1, reduced), spend(1, acceptor), form(1, donor), form(1, oxidized)],
                       publish_extent=True)


class OxoadipateCycle(ArmCycle):
    # Preserve the single capture used for oxoglutarate by l10_dlst.
    source = "Assume coupled capture and acylation at unit pools in 1 T."
    e1: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    decarboxylate = cycle(
        rate=capture * e1 * substrate * ArmCycle.oxidized,
        per_cycle=[spend(1, substrate), spend(1, ArmCycle.oxidized), form(1, gas), form(1, ArmCycle.acylated)],
        publish_extent=True,
    )


class DHTKD1Cycle(ArmCycle):
    source = (
        "Human-GEM MAR20173. Match l03_dhtkd1_og unit scale and "
        "49-fold oxoadipate capture preference (PMID 29191460). "
        "ThDP stays bound through reductive glutarylation of DLST."
    )
    intermediate: Stock = reads_amount(U)
    e1: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    decarboxylate = cycle(
        rate=capture * e1 * substrate,
        per_cycle=[spend(1, substrate), move(1, e1, intermediate), form(1, gas)],
        publish_extent=True,
    )
    glutarylate = cycle(
        rate=handoff * intermediate * ArmCycle.oxidized,
        per_cycle=[move(1, intermediate, e1), move(1, ArmCycle.oxidized, ArmCycle.acylated)], publish_extent=True,
    )


active = cell.stock(matrix, "thdp_dhtkd1", U)
dld = cell.stock(matrix, "oadh_dld", U)
substrate = cell.stock(matrix, "oxoadipate", U)
glutaryl = cell.stock(matrix, "glutaryl_coa", U)
oxidized, acylated, reduced = (
    cell.stock(matrix, "oadh_dlst_" + name, U) for name in ("disulfide", "glutaryl", "dithiol")
)
bound = cell.stock(matrix, "dhtkd1_4_carboxy_1_hydroxybutyl_thdp", U)
route = DHTKD1Cycle(intermediate=bound, e1=active, e3=dld, substrate=substrate, gas=co2,
                        oxidized=oxidized, acylated=acylated, reduced=reduced, free=coa,
                        product=glutaryl, acceptor=nad, donor=nadh)
# DLD supply and loss moved to l03_dld, which exchanges this cohort
# with the free matrix pool shared with BCKDH and glycine cleavage.
# Measured: non-dividing primary human hepatocyte DHTKD1 half-lives 94.47
# and 104.948 h (Mathieson et al., PMID 29449567, row 1229, gene-level).
# Use their mean on this file family's 10 min per T clock.
loss = 0.693147 / (99.709 * 6 * T)
parts: tuple[Component, ...] = (route, *(
    part for enzyme in (active,) for part in (
        synthesis(
            enzyme, loss * (1 * U),
            source=(
                "Balance 1 U of ThDP:Mg2+ loaded E1a at the measured loss. "
                "Absorbs import and loading of new chains from a cofactor "
                "reserve the baseline does not resolve. l03_slc25a19 loads "
                "any extra apo cohort from matrix ThDP and free Mg2+."
            ),
        ),
        degradation(enzyme, loss, source="Measured hepatocyte half-life, PMID 29449567 row 1229."),
    )
))
# Net CO2 here equals bound C5 plus glutarylated arms and cumulative
# glutaryl-CoA release. Scarce oxidized arms sequester E1a away from C5 input.
start: dict[Stock, Quantity] = {
    bound: 0 * U, active: 1 * U, dld: 1 * U, substrate: 0 * U, glutaryl: 0 * U,
    oxidized: 1 * U, acylated: 0 * U, reduced: 0 * U,
}
