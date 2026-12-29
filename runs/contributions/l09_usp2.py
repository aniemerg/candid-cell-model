"""R-HSA-5689972. PMIDs 17290220 and 19838211 support USP2a
editing and stabilization of MDM2 and MDMX in cultured cells.
Use only a mobile cytosolic cohort. Assume the MDM2 tag made by
UBTD1 is accessible. MDM2 also tags MDM4, competing for common
donor with other ligases. Compare MDM2 return to nucleus and
proteasome use as the MDM4 cohort changes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_ubtd1 import mobile, tagged
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MdmEditing(Component):
    source = (
        "Assume equal apparent Km of 1 U and 1/T turnover to match "
        "dilute USP15 editing. One package per client, buffered water."
    )
    enzyme: Stock = reads_amount(U)
    ub2: Stock = reads_amount(U)
    ub4: Stock = reads_amount(U)
    mdm2: Stock = reads_amount(U)
    mdm4: Stock = reads_amount(U)
    tags: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme / (half + ub2 + ub4)
    rescue2 = cycle(rate=_rate * ub2, per_cycle=[move(1, ub2, mdm2), form(1, tags)], publish_extent=True)
    rescue4 = cycle(rate=_rate * ub4, per_cycle=[move(1, ub4, mdm4), form(1, tags)], publish_extent=True)


active, client, marked, released, busy, peptides = (cell.stock(cytosol, name, U) for name in (
    "active_usp2a", "mobile_mdm4", "tagged_mdm4", "usp2a_detached_packages",
    "proteasome_mdm4", "mdm4_peptide_equivalents"))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional mobile USP2a cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T USP15 lifetime."),
    Tagging(ligase=mobile, donor=donor, client=client, tagged=marked).named("mdm2_tag_mdm4"),
    Access(pool=marked).named("tagged_mdm4_access"),
    # l05_fam193a binds mobile MDM4, a second draw beside direct tagging.
    Access(pool=client).named("mobile_mdm4_access"),
    MdmEditing(enzyme=active, ub2=tagged, ub4=marked, mdm2=mobile, mdm4=client, tags=released),
    Delivery(extracted=marked, available=free, occupied=busy).named("deliver_mdm4"),
    Process(bound=busy, free=free, products=peptides).named("process_mdm4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, client, marked, released, busy, peptides)}
