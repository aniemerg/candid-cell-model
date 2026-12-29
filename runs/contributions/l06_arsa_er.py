"""UPB-P15289-Q8NBK3, PMID 12888274, 16368756. Resolve an optional
ARSA cohort before formylglycine formation. To resolve all delivery
during a pulse, turn off l09_arsa's effective mature input. No second
synthesis or lysosomal loss. Compare sulfatide and GALC substrate at
equal precursor input across SUMF1 amounts. Each chain stays in the
precursor, activated ER or lysosomal stock until existing retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_sumf1 as fge
from runs.contributions.l09_arsa import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArsaActivation(fge.SulfataseActivation):
    source = (
        "Q8NBK3 RHEA:51152. Borrow ARSI saturation and ER cofactor "
        "accounting including two GSH per oxidation. Assume independent "
        "dilute client encounters with shared SUMF1 and equal 1 U "
        "midpoints. No ARSA-specific rate inferred from peptide assays."
    )


class ArsaArrival(Component):
    source = (
        "P15289 lysosomal destination. Assume competent sorting and "
        "a 1 T mean delay through Golgi and endosomal delivery."
    )
    ready: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    arrive = flow(source=ready, target=delivered, rate=transit * ready, publish_total=True)


precursor = cell.stock(cytosol, "er_unmodified_arsa", U)
ready = cell.stock(cytosol, "er_formylglycine_arsa", U)
parts: tuple[Component, ...] = (
    ArsaActivation(enzyme=fge.enzyme, precursor=precursor, mature=ready, reduced=fge.gsh,
                   oxidized=fge.gssg, oxygen=fge.oxygen, sulfide=fge.sulfur),
    ArsaArrival(ready=ready, delivered=active),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, ready: 0 * U}
