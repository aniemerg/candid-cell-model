"""ADPGK phosphorylates glucose only while it holds a divalent.

R-HSA-5696043 (Reactome human release 99) is the state ADPGK:Mg2+ at the ER
membrane, in glycolysis. Its reference PMID 23168256 comes from the packet
and is read as data.

What this couples. l10_adpgk runs the luminal reaction, glucose plus ADP to
glucose 6-phosphate plus AMP, with its own AXER exchange returning ADP to
the cytosol, and it states its approximation plainly: MgADP approximated by
luminal ADP with Mg buffered. This module unbuffers the divalent on the
side the Reactome state puts it, the enzyme: free ER ADPGK binds one Mg2+
reversibly, and only the loaded form phosphorylates. The stock, its start
and the enzyme turnover stay with their owner in l10_adpgk, which now wires
its reaction to the loaded form; the loading is owned here.

Where the magnesium comes from, and what sees it. From free_magnesium, the
cytosolic pool l07_slc41a1 declares at 2 U with its own access policy and
moves against sodium. So the ER glucose kinase now draws on the one
magnesium pool this cell has, and the SLC41A1 exchange sees the bound
amount leave it. That crosses a membrane the cell does not resolve:
l10_adpgk indexes its ER lumen cohort under cytosol but keeps luminal
adenylates separate, because its source resolves those; there is no luminal
magnesium pool and no ER magnesium transporter in this cell, so the
cytosolic pool stands in for the luminal divalent. That is the main
approximation here, replaceable by a luminal pool once a transporter has an
owner, and it is a stated stand-in rather than a claim that the ion is
shared freely.

Counted once, not twice. The kinetic source behind l10_adpgk measures MgADP
as the substrate and its rate law uses luminal ADP as the proxy for it.
Putting a magnesium on the enzyme here and leaving that nucleotide term
alone keeps one divalent per turnover-competent enzyme and none on the
nucleotide, so the same ion is not counted in both places. Whether the
physiological complex is enzyme-bound or substrate-bound is not settled by
what was read; the Reactome state is the annotation followed.

What changes over time. Free ER ADPGK falls while the loaded form rises,
and glucose 6-phosphate formation now follows the loaded fraction rather
than the whole enzyme, so a magnesium-poor run phosphorylates less glucose,
returns less ADP to the cytosol through AXER and so changes what
l10_exchange sees. The default cell changes a little: the enzyme starts
unloaded at 1 U free, so phosphorylation begins after loading instead of at
once, and at 2 U magnesium most of the enzyme is loaded within a few T.

Suggested comparison, not run here: at a fixed glucose pulse vary free
magnesium between 0 and 2 U and follow loaded ADPGK, glucose 6-phosphate,
luminal AMP and the ADP returned to the cytosol.

Values. Measured: the composition of R-HSA-5696043, one divalent per
enzyme. No dissociation constant for magnesium on ADPGK was found, and the
packet carries none. Borrowed: 1/(U T) association and 2 T residence, this
cell's common scale for such contacts, giving a half-loaded enzyme near
0.5 U magnesium, which is below the 2 U the cell holds. Assumed: one
magnesium per enzyme, returned when it unloads, with the loaded form
protected from the turnover that l10_adpgk owns for the free form, since a
bound cofactor is not a degron; the stand-in pool described above; no
magnesium requirement is added for the AXER exchange in the same module,
which the source does not report.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l10_adpgk import adpgk, loaded


class DivalentLoading(Component):
    source = (
        "R-HSA-5696043, one Mg2+ on ADPGK. No affinity was found, so "
        "borrow the 1/(U T) association and 2 T residence this cell uses "
        "for such contacts. The ion is held, not consumed, and returns on "
        "unloading. Only the loaded enzyme phosphorylates, which is why "
        "l10_adpgk now wires its reaction to that form."
    )
    enzyme: Stock = reads_amount(U)
    divalent: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=association * enzyme * divalent,
                 per_cycle=[move(1, enzyme, loaded), spend(1, divalent)], publish_extent=True)
    unload = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, enzyme), form(1, divalent)])


parts: tuple[Component, ...] = (
    DivalentLoading(enzyme=adpgk, divalent=mg_in, loaded=loaded).named("l11_adpgk_mg_loading"),
)
# No new stock: the loaded form is declared with its owner in l10_adpgk and
# the magnesium pool with its owner in l07_slc41a1.
start: dict[Stock, Quantity] = {}
