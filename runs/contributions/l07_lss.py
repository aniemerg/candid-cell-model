"""Connect sterol-dependent LSS expression to oxidosqualene use.

R-HSA-2426154. PMC6993871 Fig 1 found LSS mRNA responsive to
sterol status in three human cell lines. Select SREBP2 because
the mature SREBP1 pool does not resolve 1a. Use one effective
dimer footprint and assume other promoter factors permissive.
At fixed oxidosqualene and CYP51A1, change SREBP2 release and
follow lanosterol delivery and downstream FF-MAS formation.
One cyclization conserves C30. Count two mature chains per bound
template. Increased supply can leave lanosterol awaiting oxidation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_lss as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.contributions.l07_srebp1_release import LdlrBinding
from runs.contributions.l07_srebp2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SterolSupply(SirtSupply):
    source = "Borrow SIRT1 0.001 U mRNA midpoint and twofold ceiling. Effective supply includes translation and delivery."


def responsive_enzyme(gene, processes, enzyme):
    """One constitutively accessible SREBP2 footprint and one existing supply owner."""
    supply, = (p for p in processes if isinstance(p, pt.Synthesis) and p.protein is enzyme)
    site = cell.stock(nucleus, gene + "_sre", U)
    bound = cell.stock(nucleus, gene + "_srebp2_dimer", U)
    message = cell.stock(cytosol, gene + "_induced_mrna", U)
    inactive = cell.stock(cytosol, gene + "_inactive_mrna", U)
    return (
        LdlrBinding(factor=active, site=site, bound=bound).named(gene + "_sre_contact"),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=bound, message=message).named(gene + "_sre_output"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_induced_decay"),
        SterolSupply(supply=supply.produce, message=message).named(gene + "_induction"),
    ), {site: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U}  # Borrow DHCR7 template scale.


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = responsive_enzyme("lss", target.parts, target.lss)
