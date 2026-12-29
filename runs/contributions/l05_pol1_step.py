"""A finite NTP wait during nucleolar Pol I elongation.

O95602 RHEA:21248, PMID 34887565 (human Pol I elongation structure).
Resolve one CTP addition on a selected subset of productive complexes.
The nucleotide choice illustrates competition with TRNT1 and other CTP
uses. The position, frequency and waiting times are assumptions. Buffer
Mg, protons and all other additions, as in the baseline completion route.
The nascent chain stays with its polymerase through the wait.

Compare positive pause entry with zero at equal initial Pol I. Follow
47S supply to the processome and CTP available for CCA synthesis. Count
one Pol I across productive, waiting and finishing states until release.
One PPi appears per resolved incorporation. The matching CMP stays in
the RNA, including after precursor release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l07_sl1 import productive, pol1_free, pre_rrna
from runs.contributions.l12_sgpl1 import ctp
from runs.nuclear_inventory import cell, nucleus


class NucleotideWait(Component):
    source = (
        "Rapid nucleocytosolic nucleotide exchange. Set diversion to "
        "0.5/T for equal initial requests with basal completion. "
        "Assume 1 T mean substrate wait at unit CTP and 1 T for the "
        "remaining chain and release. Existing Pol I assembly and loss "
        "own enzyme turnover. Selected chains exit once without replay."
    )
    elongating: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    finishing: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    diversion = parameter(0 / T, nonnegative=True)
    addition = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    pause = flow(source=elongating, target=waiting, rate=diversion * elongating)
    incorporate = cycle(rate=addition * waiting * donor,
                        per_cycle=[move(1, waiting, finishing), spend(1, donor), form(1, released)],
                        publish_extent=True)
    finish = cycle(rate=completion * finishing,
                   per_cycle=[move(1, finishing, free), form(1, product)], publish_extent=True)


waiting = cell.stock(nucleus, "pol_i_waiting_ctp", U)
finishing = cell.stock(nucleus, "pol_i_after_cmp", U)
step = NucleotideWait(elongating=productive, waiting=waiting, finishing=finishing, free=pol1_free,
                      product=pre_rrna, donor=ctp, released=ppi)
parts: tuple[Component, ...] = (step,)
start: dict[Stock, Quantity] = {waiting: 0 * U, finishing: 0 * U}
