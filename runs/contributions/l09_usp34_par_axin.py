"""USP34 strips the RNF146 tag from ADP-ribosylated AXIN.

Reactome R-HSA-3640872 (release 99, cytosol): USP34 (Q70CQ2)
deubiquitinates AXIN1 and AXIN2 that tankyrase has ADP-ribosylated
and RNF146 has ubiquitinated, with tankyrase still in the complex.
PMID 21383061 (human cell lines and biochemical assays): USP34
controls axin levels and opposes its tankyrase-dependent
ubiquitination. No rate is reported.

l09_usp34 already trims a separate cohort, AXIN1 with a K48 tetramer,
back to mobile AXIN. It does not touch the tankyrase route of
l07_tnks, whose tagged, ADP-ribosylated AXIN could only go to the
proteasome. Add the missing reversal there. The same active USP34,
read as a catalyst, removes the one package RNF146 attached and
returns AXIN to the ADP-ribosylated, untagged stock.

This is the reuse route against proteasome delivery of the same
tagged stock. The rescued AXIN keeps its ADP-ribose, since no
glycohydrolase is built, so RNF146 can tag it again. Each such round
spends one charged package and returns one uncharged package to a
ledger that is not spendable, because its size is unresolved. USP34
therefore buys time for AXIN and proteasome slots for other cargo
at the price of ubiquitin donors. It does not yet return AXIN to
the pool LRP6 and the destruction complex use. Tankyrase is not
held in these stocks, so nothing is released for it. Silent without
the optional tankyrase and RNF146 cohorts.

Compare proteasome-bound and retired ADP-ribosylated AXIN, donor
packages and slots at equal tankyrase and RNF146 across USP34
supply. Hepatocyte USP34, 4.12e3 copies (PMID 35579278 EV2 Tab3
row 6692), is not mapped to U. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_tnks import poly, tagged
from runs.contributions.l09_usp34 import AxinEditing, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParAxinTagRemoval(AxinEditing):
    source = (
        "R-HSA-3640872, PMID 21383061. Assumed 1/(U T) at unit USP34, "
        "the per-cleavage value l09_usp34 borrows from AMSH-LP, for "
        "removal of the whole package in one step. Water buffered."
    )


packages = cell.stock(cytosol, "usp34_released_packages", U)
parts: tuple[Component, ...] = (
    ParAxinTagRemoval(enzyme=active, before=tagged, after=poly,
                      monomer=packages).named("l09_usp34_par_axin_tag_removal"),
)
start: dict[Stock, Quantity] = {packages: 0 * U}
