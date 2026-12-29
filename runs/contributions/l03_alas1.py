"""P13196 RHEA:12921. Follow PLP-loaded ALAS1 site equivalents in a
liver-like setting. Reuse the ALAS2 route from matrix ALA onward.
PMC3143606 supports heme-dependent LONP1 turnover of mature ALAS1
in human liver cells. Use newly made matrix heme b as a proxy for
accessible heme. PBG connects to PPIX via l10_urod, l03_cpox and l03_ppox.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_alas2 as ala
from runs.contributions.l03_fech import product
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticALA(Component):
    source = (
        "Borrow ALAS2 0.31 U succinyl-CoA and 1 U glycine midpoints "
        "and 1/T turnover. Assume basal loss 0.1/T at unit LONP1 and "
        "saturating ATP, doubling at 1 U heme. Buffer protons and water. "
        "Charge one ATP as lower bound per degradation."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    made: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    loss = parameter(0.1 / (U * T), nonnegative=True)
    condense = cycle(
        rate=turnover * enzyme * donor / (0.31 * U + donor) * amino / (1 * U + amino),
        per_cycle=[spend(1, donor), spend(1, amino), form(1, free), form(1, gas), form(1, made)],
        publish_extent=True,
    )
    retire = cycle(
        rate=loss * protease * enzyme * atp / (1 * U + atp) * (1 + 2 * heme / (1 * U + heme)),
        per_cycle=[spend(1, enzyme), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(matrix, "active_plp_alas1", U)
lon = cell.stock(matrix, "active_lonp1", U)
route = HepaticALA(enzyme=active, donor=ala.succinyl, amino=ala.glycine, free=ala.coa,
                   gas=ala.co2, made=ala.made, heme=product, protease=lon,
                   atp=atp_m, adp=adp_m, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Balance unit ALAS1 at high ATP without heme."),
    synthesis(lon, 0.05 * U / T, source="Assume unit assembled matrix protease."),
    degradation(lon, 0.05 / T, source="Assume 20 T mean lifetime."),
)
# At fixed substrate supply vary PPIX. Each extra ALAS1 retirement
# removes one site. Both ALAS isoforms supply two ALA per PBG.
start: dict[Stock, Quantity] = {active: 1 * U, lon: 1 * U}
