"""Feed SGMS1-generated DAG back to ceramide delivery through CERT.

Vary ER PPM1L in a PKD-positive pulse. Compare SGMS1 and UGCG product
formation. Sum modified plus available CERT and count one ATP-derived
phosphate on each unavailable molecule until dephosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_osbp import cert, dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CertFeedback(Component):
    source = (
        "Q5SGD2 RHEA:20629 PMID 18165232 VAPA-dependent CERT "
        "dephosphorylation by ER PP2Cepsilon. PMC2064413 PKD-mediated "
        "S132 phosphorylation reduces PI4P affinity and lipid transfer. "
        "Assume one reversible sentinel phosphate with negligible "
        "residual activity and permissive ER VAPA. Approximate Golgi "
        "DAG recruitment with 1 U midpoint, borrowing SGMS1 unit "
        "turnover for both reactions. Metal cofactors and water buffered."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=activity * kinase * available * atp * signal / (midpoint + signal),
                    per_cycle=[move(1, available, modified), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=removal * phosphatase * modified,
                    per_cycle=[move(1, modified, available), form(1, pi)], publish_extent=True)


kinase, phosphatase, modified = (
    cell.stock(cytosol, name, U) for name in
    ("golgi_recruitable_active_prkd1", "er_active_ppm1l", "cert_ps132")
)
parts: tuple[Component, ...] = (
    CertFeedback(kinase=kinase, phosphatase=phosphatase, signal=dag, available=cert,
                 modified=modified, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(part for enzyme in (kinase, phosphatase) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional CERT regulatory pulse."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T effective active lifetime."),
    )),
)
start: dict[Stock, Quantity] = {kinase: 0 * U, phosphatase: 0 * U, modified: 0 * U}
