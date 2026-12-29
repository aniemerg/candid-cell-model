"""Golgi PI4P docks available CERT and so sets ER to Golgi ceramide delivery.

Vary Golgi PI4P through PI4KII, TGN PI3KC2alpha, SAC1 or OSBP exchange
at fixed CERT, ER ceramide and ARF1. Compare delivered ceramide, SGMS1
sphingomyelin and DAG. Docking is read, no PI4P or CERT is consumed and
ceramide stays conserved across the two membranes. Implemented, not exercised.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l11_osbp import pip
from runs.contributions.l12_osbp import delivery


class CertGolgiDocking(Component):
    source = (
        "R-HSA-9956909 CERT1 Q9Y5P4 carrier. PMID 14685229 the CERT PH "
        "domain recognizes PI4P and its G67E loss abolishes Golgi "
        "targeting and ER to Golgi ceramide transport in cells. "
        "PMID 16895911 OSBP as regulator, kept as the existing ARF1 and "
        "VAPA-OSBP gain in l12_osbp. Replace the assumed accessible PI4P "
        "there by rapid reversible docking of the available, S132 "
        "unphosphorylated carrier with an assumed 1 U midpoint, "
        "normalized so the l12_osbp law is unchanged at 1 U Golgi PI4P. "
        "Affinity in U and bound lipid occupancy unresolved. OSBP "
        "exchange now also lowers the lipid it stimulates through. "
        "PPM1L and PKD control of the carrier stay in l11_ppm1l. Applies "
        "to the l12_osbp ceramide flow only. The dihydro, phyto and "
        "monoene transfers and the 25HC support flow keep the older "
        "PI4P-independent law until they read the same factor."
    )
    lipid: Stock = reads_amount(U)
    transfer: Flow = reads_flow(U / T)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _gain = (1 * U + midpoint) * lipid / ((midpoint + lipid) * (1 * U))
    dock = control(target=transfer, replace=transfer.baseline * _gain)


parts: tuple[Component, ...] = (
    CertGolgiDocking(lipid=pip, transfer=delivery.deliver).named("l11b_cert_pi4p_docking"),
)
start: dict[Stock, Quantity] = {}
