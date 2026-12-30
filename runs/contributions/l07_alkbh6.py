"""Recover GMP from the methylated cap nucleotide before NT5C3B.

Q3KRA9 RHEA:86547, PMID 40885392. ALKBH6 recognizes phosphorylated
m7GMP. NT5C3B hydrolysis removes eligibility. The UniProt 1.03 µM
Km for m7dGMP concerns the deoxy substrate. Use illustrative 1 U
half responses for the ribonucleotide and 2-oxoglutarate instead.
Succinate inhibition is observed. Its competitive form and 1 U
inhibition scale are assumptions. Buffer Fe and protons. Assume linear oxygen use at the 1 U reference.

Supply equal cap fragments to DcpS. Compare no ALKBH6 with active
enzyme. Free m7GMP plus m7-guanosine plus cumulative demethylation
counts nucleotide supplied by both DcpS routes. GMP enters GUK1 and
GMPR. Keep one formaldehyde per rescued cap nucleotide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_selenbp1 import carbon as released
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l03_bbox1 import keto, succinate, gas
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l04_dcps import m7gmp
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CapSalvage(Component):
    source = "PMID 40885392. Borrow NT5C3B's 1/T limiting turnover to compare branches."
    enzyme: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    demethylate = cycle(
        rate=turnover * enzyme * (oxygen / (1 * U)) * (cap / (1 * U + cap)) * (acceptor / (1 * U + inhibitor + acceptor)),
        per_cycle=[move(1, cap, recovered), move(1, acceptor, inhibitor),
                   spend(1, oxygen), form(1, co2), form(1, released)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_alkbh6", U)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
# ALKBH6 (UniProt Q3KRA9, RHEA:86547) supplies the cytosol pool read by CapSalvage.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ALKBH6", enzyme, 0.1 * U / T,
    source='Assume replacement at 1 U cytosolic enzyme.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    *expression_birth.parts,
    degradation(enzyme, 0.1 / T, source="Borrow DcpS 10 T lifetime."),
    # Three unit demands on the cap product: NT5C3B (l04_nt5c3b),
    # the salvage below and NT5C3A (l05_nt5c3a_cap). The default is two.
    RemodelerAccess(pool=m7gmp, ceiling=3 / T).named("m7gmp_access"),
    CapSalvage(enzyme=enzyme, cap=m7gmp, recovered=gmp, acceptor=keto,
               inhibitor=succinate, oxygen=oxygen, co2=gas, released=released),
)
start.update(expression_birth.start)
