"""R-HSA-1482654. PNPLA2 joins two 2-MAG into one DAG and frees glycerol.

The sibling of l10_pnpla2_transacylase, which handles the MAG-to-DAG
transfer (R-HSA-1482647) and leaves this mono-to-mono transfer out, and
the reverse of l10_pnpla2_dag_lipase (R-HSA-1482811), where the same
enzyme takes the sn-1 chain back off the DAG. Here
the acyl donor and the acceptor are both the surface 2-monoacylglycerol
that l06_dagla makes from the l05_bdkrb2 PLC pulse, so the route is
conditional on receptor occupancy in the same way: no bradykinin pulse,
no DAG, no 2-MAG, no flux.

What another component sees: the DAG that DAGLA consumed comes partly
back. Two 2-MAG return one surface 1,2-DAG, which DGKA then phosphorylates
at one ATP each (l05_bdkrb2), so PNPLA2 abundance now feeds the shared ATP
budget through DGKA, and the DAG-gated channels and kinases that read
surface_12_dag see a slower decay. The freed glycerol joins the pool GK
(l03_gk) and AQP3 (l08_aqp3) draw on. Because two 2-MAG yield one DAG,
this never regenerates more DAG than DAGLA removed.

MGLL (l10_mgll) competes for the same 2-MAG and sends its chain to free
arachidonate instead, so the two routes split the DAGLA product between
re-esterification and eicosanoid supply.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l05_pnpla2 import lipase
from runs.contributions.l06_dagla import mono


class MonoacylglycerolTransacylation(Component):
    source = (
        "Measured: Reactome R-HSA-1482654 gives the material balance and "
        "stoichiometry, two 2-monoacylglycerol at the ER membrane to one "
        "diacylglycerol and one glycerol, with PNPLA2/3 as catalyst group. "
        "Jenkins et al. 2004 J Biol Chem 279:48968 (PMID 15364929), "
        "purified human enzymes from Sf9 cells, is the event's reference: "
        "iPLA2zeta (PNPLA2) carries an acylglycerol transacylase activity "
        "alongside its triacylglycerol lipase activity, assayed with "
        "mono-olein as acyl donor. No rate constant is taken from it. "
        "PNPLA3 is not in this cell and is left out, so the catalyst group "
        "is represented by PNPLA2 alone. "
        "Borrowed: the active PNPLA2 stock, its supply and its loss from "
        "l05_pnpla2, and the 0.1/(U^2 T) transfer constant from the "
        "MAG-to-DAG transfer in l10_pnpla2_transacylase, so both PNPLA2 "
        "transfers keep one scale. ABHD5 (l03_abhd5) and G0S2 "
        "(l04_g0s2_ppara) act on that same stock, so their regulation "
        "reaches this reaction without extra wiring. "
        "Assumed: that the one active PNPLA2 handle in this cell covers the "
        "ER-membrane cohort Reactome names as well as the droplet cohort it "
        "was declared for, the same collapse l10_pnpla2_transacylase makes. "
        "Also assumed: the second order form in 2-MAG. The event does not "
        "state whether donor and acceptor binding is ordered, so treat an "
        "encounter of two 2-MAG at one enzyme as rate limiting. A measured "
        "ordered mechanism would replace this with two steps. Water is not "
        "involved: no bond to water is made or broken, the chain moves "
        "directly. The enzyme is retained."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    transacylate = cycle(
        rate=transfer * enzyme * substrate * substrate,
        per_cycle=[spend(2, substrate), form(1, product), form(1, backbone)],
        publish_extent=True,
    )


# No new stock. Two 2-MAG carry two chains and two glycerol backbones; one
# DAG plus one glycerol carries two chains and two backbones, so chains and
# backbones are each counted once. The 2-MAG allocation policy is now in its
# owner l06_dagla, since MGLL in l10_mgll also spends that pool; surface DAG
# and glycerol already carry one policy each (l06_dagla and l08_aqp3) and are
# only formed here.
parts: tuple[Component, ...] = (
    MonoacylglycerolTransacylation(enzyme=lipase, substrate=mono, product=dag,
                                   backbone=glycerol).named("l10_pnpla2_2mag_to_dag"),
)
start: dict[Stock, Quantity] = {}
