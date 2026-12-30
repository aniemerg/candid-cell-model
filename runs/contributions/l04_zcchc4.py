"""Resolve one 28S methylation within the TEX10-derived rRNA cohort.

Q9H5U6 RHEA:58724, human rRNA and recombinant enzyme analysis
(PMC6954407) support A4220 N6 methylation. That study found little
assembly effect. Apply the same joint assembly rate to both forms.
Treat post-ITS2 processing as an illustrative access window, without
asserting this is the only time the site can be modified in vivo.
No inferred change to elongation fidelity. Ignore protons.

At matched TEX10 and nuclear eL31/uL15 input compare 0.1 and 1 U
active enzyme. Follow SAH and SAM available to other methyltransferases,
and the fraction of joint assembly via marked sets. Each marked entry
removes one set and one of each protein. Cumulative transfers equal
remaining modified sets plus their incorporation extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_tex10 as rix, l05_rpl31, l06_rpl27a, l06_gtpbp4
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class A4220Transfer(SmTransfer):
    source = "Q9H5U6. Borrow 1/T transfer at unit enzyme and 4 U SAM from PRMT5."


class MarkedAssembly(Component):
    source = (
        "PMC6954407. Reuse TEX10 maturation coefficient and shared "
        "protein allocations. Borrow 3/T mobilization from joint pre-60S."
    )
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(plain, capacity=ceiling * plain, grant=proportional)
    mature = cycle(
        rate=rix.reaction.maturation * marked * el31 * ul15,
        per_cycle=[spend(1, marked), spend(1, el31), spend(1, ul15), form(1, particle)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_zcchc4", U)
marked = cell.stock(nucleus, "processed_28s_m6a4220", U)
transfer = A4220Transfer(enzyme=active, donor=sam, spent=sah, substrate=rix.processed, product=marked)
assembly = MarkedAssembly(plain=rix.processed, marked=marked, el31=l05_rpl31.imported,
                          ul15=l06_rpl27a.nuclear, particle=l06_gtpbp4.particle)
# ZCCHC4 (UniProt Q9H5U6, RHEA:58724) supplies the nucleus pool read by A4220Transfer.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ZCCHC4", active, 0.1 * U / T,
    source='Effective supply to nuclear processing sites.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    transfer, assembly,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow NOL9 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
start.update(expression_birth.start)
