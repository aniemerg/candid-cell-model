"""Extend Golgi GM3 via GD3 to GT3 or a supplied GT1b to GQ1b.

Compare GM2 delivery and CMP recycling at equal GM3 supply. Include
one, two, three or four sialates in mono-, di-, tri- and tetrasialo
gangliosides respectively. Each added sialate returns a single CMP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l11_b4galnt1 import precursor
from runs.contributions.l11_st8sia3 import TerminalAccess
from runs.contributions.l12_lactose import GalTransfer
from runs.protein_turnover import synthesis, degradation


class GdThreeSynthesis(GalTransfer):
    source = (
        "UniProt Q92185 ST8SIA1, GD3 synthase. Retain the GM3 backbone "
        "and borrow the ST3GAL5 unit rate with buffered protons. "
        "Stop its activity after the first addition in this cohort."
    )


class GangliosideExtension(Component):
    source = (
        "O15466 RHEA:41772 PMID 9199191 expressed human ST8Sia V "
        "accepts GD3 and GT1b in COS cell assays. Track GT3 and GQ1b "
        "respectively, assuming equal competing 1 U acceptor midpoints "
        "and maximal turnover 1/T at unit CMP-Neu5Ac. H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    gd: Stock = reads_amount(U)
    gt: Stock = reads_amount(U)
    gt_b: Stock = reads_amount(U)
    gq: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _rate = activity * enzyme * nucleotide / (1 * U + gd + gt_b)
    third = cycle(rate=_rate * gd, per_cycle=[move(1, gd, gt), move(1, nucleotide, released)], publish_extent=True)
    fourth = cycle(rate=_rate * gt_b, per_cycle=[move(1, gt_b, gq), move(1, nucleotide, released)], publish_extent=True)


prime, extend, gd3, gt3, gt1b, gq1b = (
    golgi_stock(name) for name in ("active_st8sia1", "active_st8sia5", "gd3", "gt3", "gt1b", "gq1b")
)
parts: tuple[Component, ...] = (
    TerminalAccess(sites=precursor).named("gm3_access"),
    GdThreeSynthesis(active=prime, donor=donor, acceptor=precursor, product=gd3, released=cmp),
    GangliosideExtension(enzyme=extend, nucleotide=donor, released=cmp, gd=gd3, gt=gt3, gt_b=gt1b, gq=gq1b),
    *(part for protein in (prime, extend) for part in (
        synthesis(protein, 0 * U / T, source="Conditional Golgi ganglioside pulse."),
        degradation(protein, 0.1 / T, source="Borrow ST8SIA2 10 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (prime, extend, gd3, gt3, gt1b, gq1b)}
