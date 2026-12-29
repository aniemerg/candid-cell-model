"""A ChREBP-dependent ER AGPAT1 cohort supplies dioleoyl PA.

R-HSA-9856604 assigns AGPAT1. Borrow the hepatic G6P signal and
two ChREBP-MLX pairs per element from FASN (PMIDs 16885160 and
17148476). Assume rapid RNA export and insertion into the ER on
translation. Human AGPAT1 lysate substrate panel PMC3199511 supports
oleoyl-CoA addition to 1-oleoyl LPA. Use the dilute limit of that
branch alone. Lysate-specific activity cannot set turnover in T.

At 0.001 U responsive sites compare available tandem units versus
none with matched LPA and oleoyl-CoA. Follow GPAT3 competition,
LPIN2 production of DAG and CEPT1 demand. Count one MLXIPL:MLX
tandem per occupied promoter, two C18:1 chains in each PA and one
CoA release per second acyl transfer. No new lipid input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l03_gpat3 as g, transcription as tx, translation as tr
from runs.contributions.l04_mlxipl import factor
from runs.contributions.l07_chrebp_acly import ChoreOutput
from runs.contributions.l07_chrebp_fasn import FasnChore, g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AgpatTransfer(g.OleoylLPAAcylation):
    source = "Q99943, PMC3199511. Borrow GPAT3 encounter 1/(U² T) for equal substrate comparison."


site = cell.stock(nucleus, "agpat1_chore", U)
bound = cell.stock(nucleus, "agpat1_chrebp_mlx_tandem", U)
message, inactive, busy, active = states = tuple(cell.stock(cytosol, k, U) for k in (
    "agpat1_mrna", "agpat1_inactive", "agpat1_ribosomes", "er_active_agpat1",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, *states)}
parts: tuple[Component, ...] = (
    FasnChore(factor=factor, site=site, bound=bound, sugar=g6p).named("agpat1_chore_contact"),
    ChoreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("agpat1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("agpat1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=active).named("translate_agpat1"),
    pt.degradation(active, 0.05 / T, source="Match AGPAT4 effective lifetime of 20 T."),
    AgpatTransfer(active=active, donor=g.oleoyl, acceptor=g.lpa, product=g.pa, released=g.coa),
)
