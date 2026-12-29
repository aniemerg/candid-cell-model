"""R-HSA-9839064 PMIDs 22262461 and 30544562. Select two
alternative inner membrane clients exposed to IMS-facing YME1L1.
Use inserted COX4I1 and newly inserted CO2 before COX20 binding.
Assume a vulnerable fraction of each free pool. Exclude assembly
intermediates already bound by chaperones or other subunits.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_afg3l2_capture import OrphanCapture
from runs.contributions.l03_timm23_sort import inserted, co2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IMSProcessing(OrphanCapture):
    source = (
        "Borrow AFG3L2 capture 0.5/(U T), 1/T escape and 1/T "
        "processing at saturating ATP. Assume one chain per hexamer "
        "and minimum one ATP per digestion. Rapid outer membrane "
        "exchange gives access to cytosolic ATP, ADP and phosphate."
    )


active, held4, held2, retired4, retired2 = (
    cell.stock(matrix, name, U) for name in (
        "ims_yme1l1_hexamer", "yme1l1_cox4i1", "yme1l1_co2",
        "yme1l1_retired_cox4i1", "yme1l1_retired_co2",
    )
)
# Inserted COX4I1 already has shared access for both assembly paths.
parts: tuple[Component, ...] = (
    *(IMSProcessing(protease=active, chain=c, bound=h, retired=r, atp=atp_c, adp=adp_c,
                    pi=phosphate_c).named(n) for c, h, r, n in (
        (inserted, held4, retired4, "yme1l1_cox4i1_capture"),
        (co2, held2, retired2, "yme1l1_co2_capture"),
    )),
    Access(pool=active).named("yme1l1_access"), Access(pool=co2).named("new_co2_access"),
    Access(pool=held4).named("yme1l1_cox4_access"), Access(pool=held2).named("yme1l1_co2_access"),
    synthesis(active, 0.05 * U / T, source="Assume unit mature protease delivery balance."),
    degradation(active, 0.05 / T, source="Assume 20 T free lifetime like COX20."),
)
# At equal COX4I1 delivery vary COX20. Compare PET100 precursor
# formation. Include both held cohorts in total YME1L1.
start: dict[Stock, Quantity] = {
    active: 1 * U, held4: 0 * U, held2: 0 * U, retired4: 0 * U, retired2: 0 * U,
}
