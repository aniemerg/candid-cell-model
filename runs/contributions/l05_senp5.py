"""Q96HI0 SENP5. Chain removal takes polySUMO-PML away from RNF4.

SENP5 already matures SUMO precursors here (l10_senp and its SUMO2 and
SUMO3 companions). The second function in the UniProt lead is
deconjugation of SUMO2 and SUMO3 from targets. Gong and Yeh 2006
(J Biol Chem 281:15869, an entry reference; transfected cells and
recombinant catalytic domain) reported that SENP5 removes poly-SUMO2
or poly-SUMO3 from PML Lys160 and Lys490, with little activity on
SUMO1 at those sites.

Client: the polySUMO-modified PML pulse of l09_rnf4, which RNF4
recognizes, ubiquitinates and sends to the nuclear proteasome
(doi:10.1038/ncb1716). Removing the chain leaves PML that RNF4 no
longer reads, so the client's lifetime rises and fewer nuclear
ubiquitin donors and proteasome slots are used. SENP5 is the catalyst
and is retained. Its supply and loss stay with l10_senp.

The chain is counted as the one chain equivalent l09_rnf4 attaches to
every PML state. Its SUMO count is unresolved, so it is kept as
released chain equivalents and is not added to mature SUMO2. Unknown
length, not zero return. Re-conjugation of cleared PML is outside.

Compare tagged PML and nuclear proteasome occupancy at an equal
polySUMO-PML pulse across active SENP5. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_rnf4 import client
from runs.contributions.l10_senp import senp5
from runs.nuclear_inventory import cell, nucleus


class ChainRemoval(Component):
    source = (
        "Q96HI0 GO:0070139, J Biol Chem 281:15869. No catalytic "
        "efficiency is converted. Assumed: 0.5/(U T) at dilute client, "
        "above the 0.375/(U T) SENP5 precursor scale of l10_senp_sumo2 "
        "to reflect its SUMO2/3 preference. Rank only. One event "
        "removes the whole chain equivalent. Water buffered. The "
        "nucleoplasmic accessible SENP5 fraction of l10_senp is used."
    )
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * modified,
                   per_cycle=[move(1, modified, cleared), form(1, chains)],
                   publish_extent=True)


cleared = cell.stock(nucleus, "senp5_desumoylated_pml", U)
chains = cell.stock(nucleus, "senp5_released_sumo23_chain_equivalents", U)
editing = ChainRemoval(
    enzyme=senp5, modified=client, cleared=cleared, chains=chains,
).named("l05b_senp5_pml_chain_removal")
parts: tuple[Component, ...] = (editing,)
start: dict[Stock, Quantity] = {cleared: 0 * U, chains: 0 * U}
