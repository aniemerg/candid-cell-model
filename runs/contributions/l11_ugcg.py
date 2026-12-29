"""Supply cytosol-facing GlcCer for GBA2, GLTP and FAPP2.

At fixed CERT delivery compare lactosylceramide synthesis and SGMS1
output with and without UGCG. Each GlcCer formed retains a ceramide
and glucose. Hydrolysis by GBA2 restores ceramide and free glucose
but leaves UDP-glucose regeneration to the shared metabolic routes.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_glycan import udp
from runs.contributions.l08_gltp import golgi as glccer
from runs.contributions.l10_glycogen import udp_glucose
from runs.contributions.l12_lactose import GalTransfer
from runs.contributions.l12_osbp import golgi as ceramide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CeramideGlucosylation(GalTransfer):
    source = (
        "Q16739 RHEA:12088 PMID 8643456. PMC6469711 Golgi topology. "
        "Select cytosolic UDP-glucose and release cytosolic UDP. "
        "Assume rapid equilibration of the shared Golgi ceramide pool "
        "between leaflets. Borrow SGMS1 1/T turnover at unit substrates "
        "for competition under dilute conditions. Protons buffered."
    )


active = cell.stock(cytosol, "golgi_active_ugcg", U)
parts: tuple[Component, ...] = (
    CeramideGlucosylation(active=active, donor=udp_glucose, acceptor=ceramide, product=glccer, released=udp),
    synthesis(active, 0.02 * U / T, source="Assume steady unit supply as for SGMS1."),
    degradation(active, 0.02 / T, source="Borrow SGMS1 50 T Golgi lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
