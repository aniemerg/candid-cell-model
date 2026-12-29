"""P61604. Can matrix import outpace capped HSP60 chambers?

PMID 1348860 reconstituted rat OTC trimer with rat HSP10 and
bacterial Cpn60. Test this client with the human chaperonin using
one heptameric HSPD1 ring and HSPE1 cap (PMID 32317635). Follow a
selected cohort after TOM, through the common PAM motor and one
successful folding cycle per processed chain. No claim of universal
dependence or measured cycle count. Ignore inter-ring cooperativity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_p5cs as pam
from runs.contributions.l03_cps1 import otc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixFolding(Component):
    source = (
        "Assume unit capture, 1 T closure at 3 U ATP and unit cap, "
        "and 1 T service. Reserve seven ATP on closure as a full-ring "
        "budget with one hydrolysis per site. Pool sequential binding "
        "in a linear ATP response. Assume 1 T chain depletion at 1 U "
        "folded monomer for effective trimerization."
    )
    ring: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    close = parameter(1 / (3 * U * U * T), nonnegative=True)
    service = parameter(1 / T, nonnegative=True)
    join = parameter(1 / (3 * U * U * T), nonnegative=True)
    load = cycle(rate=bind * ring * chain, per_cycle=[move(1, ring, bound), spend(1, chain)])
    seal = cycle(rate=close * bound * cap * atp,
                 per_cycle=[move(1, bound, closed), spend(1, cap), spend(7, atp)])
    open_ring = cycle(rate=service * closed, per_cycle=[
        move(1, closed, ring), form(1, cap), form(1, folded), form(7, adp), form(7, pi),
    ], publish_extent=True)
    complete = cycle(rate=join * folded * folded * folded,
                     per_cycle=[spend(3, folded), form(1, assembled)], publish_extent=True)


(ims, inner, held, chain, ring, cap, bound, closed, folded) = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "ims_pre_otc", "timm23_pam_otc", "hspa9_adp_otc", "processed_otc_chain",
        "hspd1_ring", "hspe1_cap", "hspd1_otc", "hspd1_otc_hspe1_atp7", "folded_otc_chain",
    )
)
# Mathieson PMID 29449567 Data 2 row 2105 primary hepatocyte HSPE1
# half-lives 176.69 and 172.768 h. Use mean for free cap turnover only
# with the illustrative 10 min/T clock of l03_slc25a13.
loss = 0.693147 / (174.729 * 6)
parts: tuple[Component, ...] = (
    pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named("otc_pam"),
    pam.MatrixMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=held,
                    imported=chain, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named("otc_import"),
    MatrixFolding(ring=ring, cap=cap, chain=chain, bound=bound, closed=closed, folded=folded,
                  assembled=otc, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate),
    Access(pool=cap).named("hspe1_access"),
    # Client loading here and lysine methacrylation in l03_kmea both
    # draw on the free ring.
    Access(pool=ring).named("hspd1_ring_access"),
    synthesis(cap, 0 * U / T, source="Optional matrix delivery in heptamers."),
    degradation(cap, loss / T, source="Free HSPE1 cap turnover proxy above."),
)
# Replace direct OTC supply with threefold precursor equivalents.
# Vary caps and compare citrulline production and P5CS import. Count
# one OTC chain per intermediate, seven HSPE1 and seven HSPD1 per
# closed chamber, and eight ATP spent per completed imported chain.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
