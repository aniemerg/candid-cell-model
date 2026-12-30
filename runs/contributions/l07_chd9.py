"""ATP-dependent remodeling of an optional nucleolar rDNA cohort.

Q3L8U1 RHEA:13065 and PMID 25689118. Recombinant CHD9 repositions
nucleosomes and nucleolar CHD9 associates with active ribosomal loci
in mammalian cells. Use promoter exposure as a conditional hypothesis
in the mesenchymal context. Association alone does not establish
direction or a direct change in Pol I catalytic rate.

Set rewrapping to 1/T as in l07_bwich and compare 0 and 0.5 U
nucleolar CHD9 at equal B-WICH supply. Capture competes for wrapped
templates. Abort returns a wrapped site. Completion produces one
SL1-ready promoter and one ADP plus phosphate. Follow 47S production.
Include held sites with promoter totals and with the enzyme cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sl1 import sl1_ready
from runs.contributions.l07_wrapping import wrapped
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class NucleolarContact(NucleosomeContact):
    source = "PMID 25689118. One CHD9 per rDNA template, 2 T mean dissociation time."


class Chd9Exposure(Component):
    source = (
        "PMID 25689118. Borrow B-WICH effective 0.4/T at unit ATP per "
        "captured enzyme and one ATP per exposure. Rapid nuclear exchange."
    )
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    expose = cycle(
        rate=activity * occupied * atp,
        per_cycle=[move(1, occupied, ready), form(1, enzyme), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "nucleolar_chd9", U)
held = cell.stock(nucleus, "chd9_wrapped_rdna", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, held: 0 * U}
capture = NucleolarContact(reader=enzyme, free=wrapped, bound=held)
opening = Chd9Exposure(
    occupied=held, enzyme=enzyme, ready=sl1_ready, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    capture, opening,
    RemodelerAccess(pool=enzyme).named("chd9_access"),
    RemodelerAccess(pool=held).named("chd9_rdna_access"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional nucleolar CHD9 delivery."),
    pt.degradation(enzyme, 0.05 / T, source="Borrow BAZ1B 20 T free lifetime."),
)


# CHD9 (UniProt Q3L8U1, RHEA:13065) supplies the nucleus pool read by Chd9Exposure.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CHD9", enzyme, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
