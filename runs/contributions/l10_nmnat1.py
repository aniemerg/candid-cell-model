"""An alternative NMNAT1 substrate supplies cytosolic NADSYN1.

At fixed NMN and ATP compare a finite NaMN pulse against its absence.
Observe NAD production by l12_nampt and l06_nadsyn1 separately. Each
turnover transfers ATP's adenylyl group to NaMN and releases PPi.
Count ternary sites with free enzyme and include their ATP and NaMN
until turnover. No second synthesis or normal NMN reaction here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_nadsyn1 import naad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_nampt import nmnat, nmn
from runs.nuclear_inventory import cell, nucleus


class NaadFormation(Component):
    source = (
        "Q9HAN9, PMID 17402747 human initial rates support ATP before "
        "NMN and comparable NaMN efficiency. Assume rapid ATP occupancy "
        "before NaMN capture, buffered Mg and rapid NaAD export. Borrow "
        "apparent ATP and NMN Km of 40 and 34 micromolar (PMIDs 16118205, "
        "17402747) at local 100 micromolar/U as occupancy and competition "
        "scales. Apply NMN scale to NaMN as a proxy, not a measured Kd. "
        "Assume capture and committed release each 1/T at saturation "
        "for maximal throughput 0.5/T as in l12_nampt at unit inputs."
    )
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    capture = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    _primed = enzyme * donor / (0.4 * U + donor)
    bind = cycle(rate=capture * _primed * substrate / (0.34 * U + competitor + substrate),
                 per_cycle=[spend(1, enzyme), spend(1, donor), spend(1, substrate), form(1, held)])
    deliver = cycle(rate=release * held,
                    per_cycle=[spend(1, held), form(1, enzyme), form(1, product), form(1, diphosphate)],
                    publish_extent=True)


namn = cell.stock(nucleus, "nicotinic_acid_mononucleotide", U)
held = cell.stock(nucleus, "nmnat1_atp_namn", U)
reaction = NaadFormation(enzyme=nmnat, held=held, donor=atp_c, substrate=namn,
                         competitor=nmn, product=naad, diphosphate=ppi)
parts: tuple[Component, ...] = (reaction, Access(pool=nmnat).named("nmnat1_access"))
start: dict[Stock, Quantity] = {namn: 0 * U, held: 0 * U}
