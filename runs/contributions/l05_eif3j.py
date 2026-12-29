"""O75822. Human 40S probing PMID 17588516 locates eIF3j in the
entry channel and finds initiator tRNA restores mRNA affinity.
Treat assembled eIF3 from l05_eif3e as a core lacking exchangeable j.
In this optional route a core and j recruit a free equivalent,
including its reserved 60S. No message loads until ready eIF2 brings
buffered initiator tRNA. Assume j recycles by stable scanning, allowing
the same DHX29 steps and eIF3 return as direct CDC25C recruitment.
Include the waiting complex in ribosome, eIF3 and j balances.
Assume 2/T recruitment at unit reactants and 2 T residence like eIF3e,
then 1/T commitment at unit eIF2 and message as for l05_dhx29.
Use a closed j pulse so the original direct route remains available."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import proportional, share
from runs.contributions.l05_dhx29 import licensed, scanning
from runs.contributions.l05_eif3e import assembled
from runs.contributions.l05_exchange import ready
from runs.contributions.translation import free


class JRecruitment(Component):
    source = __doc__
    j: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(waiting, capacity=ceiling * waiting, grant=proportional)
    recruit = parameter(2 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    commit = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=recruit * j * core * free,
                 per_cycle=[spend(1, j), spend(1, core), spend(1, free), form(1, waiting)])
    split = cycle(rate=release * waiting,
                  per_cycle=[spend(1, waiting), form(1, j), form(1, core), form(1, free)])
    load_message = cycle(
        rate=commit * waiting * ready * licensed,
        per_cycle=[spend(1, waiting), spend(1, ready), spend(1, licensed),
                   form(1, scanning), form(1, j)], publish_extent=True,
    )


j = cell.stock(cytosol, "free_eif3j", U)
waiting = cell.stock(cytosol, "eif3_eif3j_40s", U)
reaction = JRecruitment(
    j=j,
    waiting=waiting,
    core=assembled,
    free=free,
    ready=ready,
    licensed=licensed,
    scanning=scanning,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    j: 0 * U,
    waiting: 0 * U,
}
