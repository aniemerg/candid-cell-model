"""PMID 35027551, mature acyl-ghrelin at human GHSR1a.
JBC PII S0021925818820270 reports basal Gq/PLC signaling around
half maximal in heterologous cells. Approximate by halving basal
Gq capture in the low occupancy limit. No cellular amplitude fit.

Use a recipient cell with supplied external octanoyl-ghrelin,
distinct from the producer's Golgi prohormone. Compare PLC lipid
use at equal receptor with or without peptide before internalization.
PMID 15232612 motivates a cytoskeletal readout but does not justify
a direct receptor-actin reaction. Count one receptor in each state,
one peptide in bound and coupled and one GDP:Gq in basal and coupled.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gpr83 import BasalCapture, Gpr83Loading, resting, active, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GhrelinCapture(NeurokininBCapture):
    source = (
        "Borrow TACR3 1/(U T) ligand and Gq capture and nucleotide "
        "exchange, 1/T release and 2/T access. Assume peptide binding "
        "requires free receptor and remains possible after basal exchange."
    )


peptide, receptor, bound, coupled, basal = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "outside_octanoyl_ghrelin", "surface_ghsr1a", "ghrelin_ghsr1a",
        "ghrelin_ghsr1a_gnaq_gdp", "basal_ghsr1a_gnaq_gdp",
    )
)
parts: tuple[Component, ...] = (
    GhrelinCapture(ligand=peptide, receptor=receptor, bound=bound, ternary=coupled,
                   inactive=resting, engaged=active, donor=gtp, displaced=gdp),
    BasalCapture(scaffold=receptor, partner=resting, assembled=basal,
                 association=0.5 / (U * T), release=1 / T).named("ghsr_basal_capture"),
    Gpr83Loading(occupied=basal, receptor=receptor, alpha=active,
                 donor=gtp, displaced=gdp).named("ghsr_basal_exchange"),
    Access(pool=receptor).named("ghsr_surface_access"),
    Access(pool=basal).named("ghsr_gnaq_access"),
    synthesis(receptor, 0 * U / T, source="Optional GHSR-positive surface pulse."),
    degradation(receptor, 0.05 / T, source="Borrow QRFP receptor free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
