"""Hepatic carbohydrate-responsive ACLY feeds citrate cleavage.

R-HSA-9856549, PMIDs 16885160 and 17148476. Assume G6P-sensitive
recruitment of the same tandem ChREBP-MLX allotments as FASN.
Lump export into completion and translation into the existing ACLY
supply. Follow l09_klhl25_acly in counting chain equivalents in
rapidly exchanging tetramers (PMID 31873304). Only unmodified
cytosolic ACLY receives this supply, leaving S455 marking separate.

At equal MLX and citrate compare 0.001 U ACLY sites with no added
sites. Follow competition with FASN for tandem units, KLHL25 capture,
acetyl-CoA production for ACC1 and OAA supplied to MDH1. Count two
MLX and two ChREBP per occupied element. A citrate cleavage returns
four carbons to OAA and two to the shared acetyl donor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_acly as a, transcription as tx, translation as tr
from runs.contributions.l04_mlxipl import factor
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_chrebp_fasn import FasnChore, g6p
from runs.contributions.l07_znf410 import MotorDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ChoreOutput(MNTTemplate):
    source = "PMID 16885160. Borrow FASN initiation weight per competent tandem element."


class ChoreDelivery(MotorDelivery):
    source = "Assume 0.001 U message midpoint and maximal increment balancing 1 U free enzyme loss."


def responsive_supply(gene, supply, maximum):
    """One optional tandem site drives a single existing cytosolic protein source."""
    site = cell.stock(nucleus, gene + "_chore", U)
    bound = cell.stock(nucleus, gene + "_chrebp_mlx_tandem", U)
    message = cell.stock(cytosol, gene + "_chore_mrna", U)
    inactive = cell.stock(cytosol, gene + "_chore_inactive", U)
    components = (
        FasnChore(factor=factor, site=site, bound=bound, sugar=g6p).named(gene + "_chore_contact"),
        ChoreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=bound, message=message).named(gene + "_chore_output"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_chore_decay"),
        ChoreDelivery(message=message, supply=supply.produce, maximum=maximum).named(gene + "_chore_delivery"),
    )
    return components, {s: 0 * U for s in (site, bound, message, inactive)}


supply, = (r for r in a.parts if isinstance(r, pt.Synthesis) and r.protein is a.acly)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = responsive_supply("acly", supply, 0.1 * U / T)
