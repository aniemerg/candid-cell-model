"""SC02 illustrative turnover and recruitment in one nucleus.

Rates, amounts and shared access are illustrative. Count KDM6A explicitly.
Other activities still lump catalyst supply and cofactors. Methyl donors
and ubiquitin remain outside this inventory.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.nuclear_inventory import cell, h2a, h2aub, marked, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


# One reference unit of catalytically available nuclear protein is a scale
# convention. Keep this denominator fixed when varying the initial amount.
KDM6A_REFERENCE = 1 * U


class KDM6A(Component):
    """Track the pooled signal on methylated sites.

    Hong et al. 2007, Fig. 1D-F (doi:10.1073/pnas.0707292104) found dose
    dependence on core histones and different activity on peptide substrates.
    Assume a linear enzyme response at fixed cofactors and unsaturated sites.
    The reference 0.3/T is inherited from SC02. No conversion of purified
    peptide kinetics to nuclear U/T is justified here.

    Berry et al. (2017, PMC5409831, Fig. 1) resolve individual methyl
    states. Here a return to available pools the intervening steps and
    represents net signal loss. Catalytic event counts remain unresolved.
    """

    source = (
        "O15550 GO:0071558 and BRENDA EC 1.14.11.68 (human O15550). "
        "Hong et al. doi:10.1073/pnas.0707292104, purified UTX and core histones. "
        "Per-reference activity and its linear scaling are illustrative."
    )
    active: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    activity = parameter(0.3 / T, nonnegative=True)
    erase = flow(
        source=methyl, target=available,
        rate=activity * (active / KDM6A_REFERENCE) * methyl, publish_total=True,
    )


class CDYL2(Component):
    """Reversible recruitment, with pooled methylation as a me3 proxy.

    Count reader molecules near chromatin, without reserving individual
    H3 sites. A reader can linger after the signal disappears.
    """

    source = "Q8N8U2 GO:0061628, row 547109. Electronic inference (IEA) only."
    methyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    association = parameter(0.4 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    recruit = flow(
        source=free, target=recruited, rate=association * methyl * free, publish_total=True,
    )
    release = flow(
        source=recruited, target=free, rate=dissociation * recruited, publish_total=True,
    )


class PRC1(Component):
    """CPX-7544 only (RING2-PCGF4-CBX2-PHC3).

    Description says CBX2 may recognize H3K27me3 and this may be secondary.
    Hypothesize that recruitment increases ligase activity. Keep the extra
    rate below basal over this example's 0–4 U methyl proxy range.
    """

    source = "CPX-7544 Description and GO:0140862 (ECO:0005547, inferred)."
    methyl: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    basal = parameter(0.15 / T, nonnegative=True)
    sensitivity = parameter(0.025 / (U * T), nonnegative=True)
    monoubiquitinate = flow(
        source=available, target=modified,
        rate=(basal + sensitivity * methyl) * available, publish_total=True,
    )


class PRDUB(Component):
    """Return H2AK119ub1 sites to the same H2A pool used by PRC1."""

    source = "CPX-414 Description, nucleosomal H2AK119ub1. ECO:0000353 supports interaction."
    modified: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    activity = parameter(0.2 / T, nonnegative=True)
    remove = flow(source=modified, target=available, rate=activity * modified, publish_total=True)


cdyl2_free = cell.stock(nucleus, "cdyl2_free", U)
cdyl2_bound = cell.stock(nucleus, "cdyl2_bound", U)
kdm6a = cell.stock(nucleus, "active_kdm6a", U)
# Choose one nominal enzyme lifetime per four-T observation window so a
# synthesis pause is visible. Match supply to loss only at the reference.
kdm6a_supply = synthesis(
    kdm6a, 0.25 * U / T,
    source="Assumed supply of active nuclear KDM6A, including translation, folding and import.",
)
kdm6a_loss = degradation(
    kdm6a, 0.25 / T,
    source="Assumed first-order degradation. The modeled 4 T lifetime is not a measurement.",
)
start: dict[Stock, Quantity] = {
    cdyl2_free: 1 * U, cdyl2_bound: 0 * U, kdm6a: KDM6A_REFERENCE,
}
eraser = KDM6A(active=kdm6a, methyl=marked, available=unmarked)
reader = CDYL2(methyl=marked, free=cdyl2_free, recruited=cdyl2_bound)
prc1 = PRC1(methyl=marked, available=h2a, modified=h2aub)
prdub = PRDUB(modified=h2aub, available=h2a)
parts: tuple[Component, ...] = (kdm6a_supply, kdm6a_loss, eraser, reader, prc1, prdub)


# O15550. Resolve supply through the existing expression switch. The
# representative UniProt chain and current Select coding lengths differ.
# Keep effective message entry here, with no isoform-specific Pol II time.
# Hold the existing 4 T free lifetime fixed. Binding protects until release.
expression_birth = expression_sources.replace_supply(
    parts, "KDM6A", kdm6a, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
if expression_birth.entry is not None:
    # Keep the existing synthesis-pause handle on the selected route.
    # With explicit RNA, stopping the drive leaves already made messages
    # and engaged ribosomes available to complete their work.
    kdm6a_supply = expression_birth.entry
