"""Connect an optional ER O-mannose pulse to the Golgi core-M3 acceptor.

Assume the sites tracked by l12_pigb in this scenario are eligible alpha-DG
sites, one per receptor. Each stage retains a single site. Two transfers
release two UDP before one luminal ATP is spent per completed core. The
phosphorylation step lumps subsequent delivery to Golgi without a second
generic cargo. Supply Dol-P-Man to initiate the cohort. Follow Golgi linker
extent and the effect of ATP consumption on ER ADP countertransport.

R03 Q8NAT1 GO:0008375 IDA 549031 and ER IDA 549044–6. PMID 23929950
supports sequential GlcNAc and GalNAc addition before POMK recognition of
the trisaccharide. Use the glycan acceptor established for dystroglycan,
not direct transfer of GlcNAc to a bare serine. Model the ER as in l05_ugt8.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import acceptor
from runs.contributions.l05_ugt8 import udp
from runs.contributions.l10_adpgk import adp_er, atp_er
from runs.contributions.l12_pigb import modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreM3Step(Component):
    source = (
        "PMID 23929950, one donor per processed site. Assume dilute substrate "
        "and donor dependence, matching 1 T waits at unit inputs to isolate "
        "donor limitation. No competing O-mannose branches or site loss."
    )
    active: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * site * donor,
        per_cycle=[move(1, site, product), move(1, donor, released)], publish_extent=True,
    )


pomgnt2, b3galnt2, pomk = (
    cell.stock(cytosol, "er_active_" + name, U) for name in ("pomgnt2", "b3galnt2", "pomk")
)
glcnac = cell.stock(cytosol, "er_udp_glcnac", U)
galnac = cell.stock(cytosol, "er_udp_galnac", U)
pair = cell.stock(cytosol, "er_glcnac_o_mannose", U)
triple = cell.stock(cytosol, "er_galnac_glcnac_o_mannose", U)
initiate = CoreM3Step(active=pomgnt2, site=modified, donor=glcnac, product=pair,
                      released=udp).named("pomgnt2_transfer")
extend = CoreM3Step(active=b3galnt2, site=pair, donor=galnac, product=triple,
                    released=udp).named("b3galnt2_transfer")
license_core = CoreM3Step(active=pomk, site=triple, donor=atp_er, product=acceptor,
                          released=adp_er).named("pomk_phosphorylation")
parts: tuple[Component, ...] = (
    initiate, extend, license_core,
    *(part for enzyme in (pomgnt2, b3galnt2, pomk) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced delivery to ER."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T mean lifetime as in l12_pigb."),
    )),
)
# Synthetic donor pulses in ER, before any of these sites have been extended.
start: dict[Stock, Quantity] = {
    pomgnt2: 1 * U, b3galnt2: 1 * U, pomk: 1 * U,
    glcnac: 1 * U, galnac: 1 * U, pair: 0 * U, triple: 0 * U,
}
