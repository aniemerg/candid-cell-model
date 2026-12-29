"""SMAD2:SMAD4 on the furin P1 promoter raises Golgi furin supply.

R-HSA-9733203, with R-HSA-9733216 for the promoter contact. PMID
11424093 (HepG2 cells, luciferase reporters of the three fur
promoters) found P1 the strongest and most TGF-beta1 sensitive, at
3.2-fold with 5 ng/ml TGF-beta1 against 2.4 and 2.1 for P1A and
P1B. Smad2 with Smad4 raised P1 activity, a dominant-negative Smad2
and Smad7 lowered it, and FAST-1 strongly enhanced it. Smad3 is not
mentioned, so select the nuclear SMAD2:SMAD4 pair.

Use one effective P1 footprint for the pair. FAST-1 and other
DNA-binding partners are assumed permissive. The induced message
scales the existing effective Golgi furin supply of
l06_cdh1_cleavage, which absorbs translation, ER passage and
autocatalytic activation. Take the measured 3.2-fold as the ceiling
on that supply. This is a borrowed use: reporter fold is not protein
renewal, and the 0.001 U message midpoint is assumed. Contact rates
and template weight are borrowed.

Compare a TGFBR1 pulse with none at matched proprotein inputs.
Follow active furin and the clients that share it, including
latent TGF-beta assembly, E-cadherin prodomain removal and the
coagulation and matrix precursors. The pair is drawn from the
reporter, CDKN2B, Sp1 and TAZ routes. Count one pair per occupied
template. Furin loss stays with its owner. Implemented, not run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l06_cdh1_cleavage as target, transcription as tx, translation as tr
from runs.contributions.l07_rbpms import ReporterBinding, ReporterOutput, imported
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class FurinSite(ReporterBinding):
    source = "PMID 11424093 for Smad2 and Smad4 dependence. Borrow AFP-like gating, 1 T association, 2 T residence."


class FurinOutput(ReporterOutput):
    source = "PMID 11424093 for direction. Borrow the 0.001 U background Pol II weight and rapid export."


class FurinSupply(Component):
    source = (
        "PMID 11424093: 3.2-fold P1 reporter response, used as the ceiling on "
        "effective supply. Assume a 0.001 U induced message midpoint."
    )
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    induce = control(target=supply, replace=supply.baseline * (1 + 2.2 * message / (0.001 * U + message)))


site, occupied = (cell.stock(nucleus, key, U) for key in ("furin_p1", "furin_p1_smad2_smad4"))
message, inactive = (cell.stock(cytosol, key, U) for key in ("furin_induced_mrna", "furin_inactive_mrna"))
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.furin)
parts: tuple[Component, ...] = (
    FurinSite(free=imported, vacant=site, bound=occupied, opened=ac.opened,
              closed=ac.closed).named("l07_furin_p1_smad2_contact"),
    FurinOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l07_furin_p1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_furin_induced_decay"),
    FurinSupply(supply=supply.produce, message=message).named("l07_furin_induction"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {site: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U}
