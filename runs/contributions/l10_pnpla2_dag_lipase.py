"""R-HSA-1482811. PNPLA2 takes the sn-1 chain off surface 1,2-DAG.

The forward half of the pair in l10_pnpla2_2mag_to_dag: PNPLA2 hydrolyzes
DAG to 2-MAG and a long-chain fatty acid, then rejoins two 2-MAG into one
DAG. Over both steps PNPLA2 alone turns two surface DAG into one DAG, one
glycerol and two free chains, so it never regenerates more DAG than it
removed.

Which DAG matters here. l05_pnpla2 stops its droplet lipolysis at
1,3-diacylglycerol, and no acyl can be removed from a 1,3-DAG to leave a
2-MAG, so Reactome's 2-MAG product places this step on the 1,2-DAG pool
instead: the surface DAG that PLC makes in l05_bdkrb2. Positional
specificity, not a conflict of sources, is what separates the two.

What limits the step is the active PNPLA2 pool itself, and that is where
the new connection lies: until now PNPLA2 touched only droplet lipids.
ABHD5 (l03_abhd5) raises that pool and G0S2 (l04_g0s2_ppara) sequesters
it, so lipolytic regulation now reaches the bradykinin DAG pool too. What
another component sees: the 2-MAG this makes is contested by MGLL
(l10_mgll, which sends the chain to free arachidonate for ALOX12), by the
PNPLA2 transacylation and by AWAT2 (l10_awat2_mag); the DAG it removes is
one DGKA would otherwise phosphorylate at one ATP, and DAGLA (l06_dagla)
competes for the same DAG through the shared policy there.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l05_pnpla2 import lipase
from runs.contributions.l06_dagla import acid, mono


class DiacylglycerolHydrolysis(Component):
    source = (
        "Measured: Reactome R-HSA-1482811 gives the material balance, DAG "
        "plus water to 2-MAG and one long-chain fatty acid anion at the ER "
        "membrane, one of each, with PNPLA2/3 as catalyst group. Jenkins et "
        "al. 2004 J Biol Chem 279:48968 (PMID 15364929), purified human "
        "enzymes from Sf9 cells, is the PNPLA2 reference behind it. "
        "Not transferred: the event's other two references, He et al. 2010 "
        "J Biol Chem 285:6706 (PMID 20034933) and Basantani et al. 2011 J "
        "Lipid Res 52:318 (PMID 21068004), both concern PNPLA3, its I148M "
        "variant and Pnpla3-deficient mice. PNPLA3 is not in this cell, so "
        "the catalyst group is PNPLA2 alone and no rate is taken from them. "
        "Borrowed: the active PNPLA2 stock with its supply and loss from "
        "l05_pnpla2, and the unresolved sn-1 fatty acid pool from "
        "l06_dagla. That pool is named for its first owner, but the species "
        "is the same: an sn-1 long-chain acid of unresolved identity taken "
        "off the same surface 1,2-DAG, so it is reused rather than "
        "redeclared. Water is implicit, as elsewhere in this cell. "
        "Assumed: 0.05/(U T), a tenth of the 0.5/(U T) triacylglycerol "
        "hydrolysis in l05_pnpla2. That module cites Gao 2007 Biochem "
        "Biophys Res Commun 360:501 (PMID 17603008) for PNPLA2 making "
        "little further progress on its diacylglycerol product, and Jenkins "
        "et al. report the DAG activity without a constant this cell can "
        "use, so a weak but non-zero DAG lipase is the defensible reading. "
        "The tenfold ratio is a placeholder, replaceable by a measured "
        "DAG-to-TAG activity ratio for human PNPLA2. "
        "Also assumed: that the one active PNPLA2 handle covers the ER "
        "membrane cohort Reactome names as well as the droplet cohort it "
        "was declared for, as in l10_pnpla2_transacylase. The enzyme is "
        "retained, and the sn-2 chain stays on the glycerol backbone."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    hydrolysis = parameter(0.05 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=hydrolysis * enzyme * substrate,
        per_cycle=[move(1, substrate, product), form(1, chain)],
        publish_extent=True,
    )


# No new stock. The surface DAG and the 2-MAG each keep one allocation policy
# in l06_dagla, their contested pools' owner file; the sn-1 acid is only formed
# here and in l06_dagla. One DAG gives one 2-MAG and one free chain, so the
# glycerol backbone is counted once and the chain exactly once.
parts: tuple[Component, ...] = (
    DiacylglycerolHydrolysis(enzyme=lipase, substrate=dag, product=mono,
                             chain=acid).named("l10_pnpla2_dag_lipase"),
)
start: dict[Stock, Quantity] = {}
