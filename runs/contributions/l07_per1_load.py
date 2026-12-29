"""Replace PER1's instantaneous average with finite E-box occupancy.

R-HSA-9922982 assigns four dimers, one CREBBP and one KMT2A to a
loaded promoter. Follow its participant count despite uncertainty
about additional sites. Mouse promoter work (PMID 10857746) supports
additive contributions. Model an initial E1E2 pair, concerted loading
of both cofactors as for PER2 and two additional occupied sites as
one effective step. Assume half output at two coactivated sites,
full at four, and homotypic pairs in each arm. These are provisional
weights and order, not measured cooperativity or human kinetics.

At equal NPAS2 and DBP, CLOCK can sequester KMT2A from PER2 and
recruit more dimers after coactivation. DBP can still fill unused
PER1 capacity. Sum promoter states to 0.001 U. Count two dimers in
docked and loaded, four in full, one of each cofactor in loaded and
full. Acetyl and methyl donors are unchanged by association.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l07_dbp as db, l07_per1 as p, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_per2 import TandemBinding
from runs.nuclear_inventory import cell, nucleus


class Per1Coactivation(Component):
    source = "Keep DBP half response, NAMPT deduction and PER2-like feedback on the PER1 third."
    direct: Flow = reads_flow(U / T)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    cry: Stock = reads_amount(U)
    per: Stock = reads_amount(U)
    dbp: Stock = reads_amount(U)
    clock_pair: Stock = reads_amount(U)
    npas_pair: Stock = reads_amount(U)
    clock_full: Stock = reads_amount(U)
    npas_full: Stock = reads_amount(U)
    allocation = control(
        target=direct,
        replace=(1 - p.allocation.fraction) * ac.elongation.turnover * p.d.per1_weight.of(
            productive * (0.125 * U / (actb + aldh2 + 1 * U))
            * (0.5 * (clock_pair + npas_pair) + clock_full + npas_full) / (0.001 * U)
            / (1 + (cry / (0.01 * U)) * (1 + per / (0.01 * U))),
            productive, actb, aldh2, dbp, 0.0001 * U,
        ),
    )


site = cell.stock(nucleus, "per1_promoter", U)
start: dict[Stock, Quantity] = {site: 0.001 * U}
parts: tuple[Component, ...] = (RemodelerAccess(pool=site).named("per1_locus_access"),)
states = {}
for name, factor in (("per1_clock", db.clock_bmal1), ("per1_npas2", p.pair)):
    docked = cell.stock(nucleus, name + "_tandem", U)
    loaded = cell.stock(nucleus, name + "_tandem_crebbp_kmt2a", U)
    full = cell.stock(nucleus, name + "_four_crebbp_kmt2a", U)
    states[name] = (loaded, full)
    start.update({docked: 0 * U, loaded: 0 * U, full: 0 * U})
    parts += (
        TandemBinding(dimer=factor, site=site, docked=docked).named(name + "_dock"),
        RemodelerAccess(pool=docked).named(name + "_access"),
        db.DbpRecruitment(docked=docked, mll=db.kmt2a, cbp=db.crebbp, active=loaded).named(name + "_load"),
        RemodelerAccess(pool=loaded).named(name + "_loaded_access"),
        TandemBinding(dimer=factor, site=loaded, docked=full).named(name + "_additional"),
    )

original, = (component for component in p.parts if isinstance(component, p.Per1Message))
parts += (
    Per1Coactivation(direct=original.transcribe, productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, cry=p.c.cry, per=p.c.per, dbp=p.d.dbp,
                     clock_pair=states["per1_clock"][0], clock_full=states["per1_clock"][1],
                     npas_pair=states["per1_npas2"][0], npas_full=states["per1_npas2"][1]),
)
