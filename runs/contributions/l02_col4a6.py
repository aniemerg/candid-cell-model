"""Conditional collagen IV alpha556 export in a basement-membrane scenario.

R03 Q14031 GO:0005587. PMID 29422532, mouse keratinized oral mucosa,
supports alpha5/6 association with the alpha112:alpha556 network. Borrow
the alpha556 composition (PMC8706311), leaving human tissue abundance and
coexpression with alpha345 open. Follow l03_collagen_iv stage labels.
Stop at secretion, since the alpha345 homotypic NC1 rule is unsuitable.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l03_collagen_iv as iv, l11_copii as coat


class Alpha556(Component):
    source = (
        "Q14031. Count two shared mature alpha5 chains per alpha6. "
        "Assume stable chains over 4 T. Borrow the alpha345 assembly "
        "law and halve the coefficient for equal alpha5 demand at unit "
        "inputs. Assume a combined limit of two alpha5 pools per T."
    )
    a5: Stock = reads_amount(U)
    a6: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(a5, capacity=limit * a5, grant=proportional)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=association * a5 * a5 * a6,
        per_cycle=[spend(2, a5), spend(1, a6), form(1, trimer)],
        publish_extent=True,
    )


class Secretion556(Component):
    source = (
        "Borrow alpha345 dispatch rate. Apply the shared COPII capacity "
        "approximation upstream by analogy to alpha1(IV) in HT-1080 cells "
        "(PMID 32554938). No explicit carrier size or extracellular assembly."
    )
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=golgi, target=secreted, rate=transit * golgi, publish_total=True)


a6 = iv.collagen("er_alpha6")
trimer = iv.collagen("er_556")
loaded = iv.collagen("copii_556")
outbound = iv.collagen("outbound_556")
golgi = iv.collagen("golgi_556")
secreted = iv.collagen("secreted_556")
assembly = Alpha556(a5=iv.a5, a6=a6, trimer=trimer)
transport = coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("collagen_556_export")
secretion = Secretion556(golgi=golgi, secreted=secreted)
parts: tuple[Component, ...] = (assembly, transport, secretion)
# Supply alpha6 and compare alpha5 limitation against coat limitation. Free
# alpha5 + alpha345 assembly extent + twice alpha556 extent is conserved.
# Include loaded in shared coat totals. No added alpha6 pulse in baseline.
start: dict[Stock, Quantity] = {
    a6: 0 * U, trimer: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U, secreted: 0 * U,
}
