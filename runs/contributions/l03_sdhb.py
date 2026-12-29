"""P21912 RHEA:40523. Human complex II with ubiquinone,
PMC10161127. Count one Fe-S-loaded SDHB, one flavinylated
SDHA and one heme-containing SDHC:D anchor per working complex.
Select the aerobic forward limb and omit internal redox delays.

GP-Q4G176-0006631. PMID 28479296 (Bowman 2017, abstract read; ACSF3
knockout human cells) calls malonate "an endogenous competitive
inhibitor of succinate dehydrogenase" and shows ACSF3 is required to
metabolize, and so detoxify, it. The matrix malonate of l11_acsf3,
imported through the dicarboxylate carrier in l08_dic_sulfate, was
read by nothing but ACSF3. It now competes with succinate here, so
ligation by ACSF3 protects succinate oxidation, the ubiquinol supply
to complex III and the proton drive. Malonate is read, not consumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.contributions.l11_acsf3 import malonate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SuccinateEntry(Component):
    source = (
        "Assume preloaded cofactors and one assembly per T at unit "
        "subunits. Use the same dilute flux as complex I per unit "
        "substrate, enzyme and Q. No direct proton pumping. Allocate "
        "matrix succinate together with citrate exchange at 2/T. "
        "PMID 28479296 names malonate a competitive inhibitor but gives "
        "no constant, and the classical malonate Ki was measured in "
        "other species. Assume a Ki equal to the 1 U scale used here "
        "for succinate, so 1 U malonate halves the rate at low "
        "succinate. Competitive form: the inhibitor divides the rate "
        "by 1 + malonate over Ki + succinate."
    )
    flavin: Stock = reads_amount(U)
    relay: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    ki = parameter(1 * U, within=(0.001, 1000))
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(
        rate=assembly * flavin * relay * membrane,
        per_cycle=[spend(1, flavin), spend(1, relay), spend(1, membrane), form(1, active)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=activity * active * substrate * q
             * (ki + substrate) / (ki + substrate + inhibitor),
        per_cycle=[move(1, substrate, product), move(1, q, qh2)], publish_extent=True,
    )


sdha, sdhb, anchor, active, fumarate = (
    cell.stock(matrix, name, U) for name in (
        "flavinylated_sdha", "fes_loaded_sdhb", "heme_sdhc_sdhd", "active_complex_ii", "fumarate",
    )
)
route = SuccinateEntry(flavin=sdha, relay=sdhb, membrane=anchor, active=active, substrate=succinate,
                       product=fumarate, q=ubiquinone, qh2=ubiquinol, inhibitor=malonate)
# PMID 29449567 Data 2 row 4252 nondividing human hepatocytes.
# Borrow SDHB half-life mean 206.305 and 207.316 h for intact
# complex retirement at 10 min/T. Closed assembly precursor pulse.
loss = 0.693147 / (206.8105 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=succinate).named("matrix_succinate_access"),
    degradation(active, loss, source="Retire intact II at SDHB proxy rate."),
)
# Vary SDHB at matched SUCLA2 flux. Each fumarate delivered means
# one Q reduced for III and one less succinate for citrate exchange.
start: dict[Stock, Quantity] = {
    sdha: 1 * U, sdhb: 0 * U, anchor: 1 * U, active: 0 * U, fumarate: 0 * U,
}
