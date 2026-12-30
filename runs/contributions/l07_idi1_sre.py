"""Sterol-responsive IDI1 renewal sets the DMAPP share of the C5 pool.

R-HSA-2426152 assigns NF-Y and Sp1 with SREBP1a or SREBP2 at the
IDI1 promoter. PMID 18654640 (human hepatocyte line, ChIP with
tiling arrays) measured SREBP1 promoter occupancy with NF-Y and Sp1
and reported no order of arrival, so use the concerted FASN
footprint. SREBP2 was not assayed there and is a Reactome inference.
Keep both alternatives on one template with equal borrowed rates.
The pooled mature SREBP1 stock does not resolve 1a from 1c.

Compare mature SREBP1 or SREBP2 at fixed NF-Y, IPP and DMAPP.
Available Sp1 is an optional supplied pool, so the promoter stays
vacant without it. Induced message raises the existing effective
IDI1 supply in l10_idi1. Follow the IPP to DMAPP exchange and the
DMAPP then seen by FDPS and TRIT1. Isomerization conserves each C5
diphosphate, so induction changes the split and not the total. Count
one trimer, one Sp1, two mature chains and one template per complex.
The twofold supply ceiling is borrowed and assumed. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_idi1 as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_fasn_sre import FasnSterol, trimer, sp1
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import active as first
from runs.contributions.l07_srebp2 import active as second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Idi1Binding(FasnSterol):
    source = (
        "PMID 18654640 for co-occupancy only. Borrow the FASN concerted "
        "encounter of 1 T at unit inputs and 2 T residence, no measured affinity."
    )


def trifactor_response(gene, processes, enzyme):
    """One template taking NF-Y, Sp1 and a dimer of either SREBP type, on an existing supply."""
    supply, = (p for p in processes if isinstance(p, pt.Synthesis) and p.protein is enzyme)
    site = cell.stock(nucleus, gene + "_promoter", U)
    message = cell.stock(cytosol, gene + "_induced_mrna", U)
    inactive = cell.stock(cytosol, gene + "_inactive_mrna", U)
    made: tuple[Component, ...] = (
        RemodelerAccess(pool=site).named("l07_" + gene + "_promoter_access"),
        tr.MessageDecay(message=message, inactive=inactive).named("l07_" + gene + "_induced_decay"),
        SterolSupply(supply=supply.produce, message=message).named("l07_" + gene + "_induction"),
    )
    # Match the DHCR7 template scale used for the other sterol-responsive enzymes.
    amounts: dict[Stock, Quantity] = {site: 0.001 * U, message: 0 * U, inactive: 0 * U}
    for label, factor in (("srebp1", first), ("srebp2", second)):
        occupied = cell.stock(nucleus, gene + "_" + label + "_nfy_sp1", U)
        amounts[occupied] = 0 * U
        made += (
            Idi1Binding(factor=factor, y=trimer, sp=sp1, vacant=site,
                        occupied=occupied).named("l07_" + gene + "_" + label + "_contact"),
            MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=occupied, message=message).named("l07_" + gene + "_" + label + "_output"),
        )
    return made, amounts


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = trifactor_response("idi1", target.parts, target.idi1_unloaded)
