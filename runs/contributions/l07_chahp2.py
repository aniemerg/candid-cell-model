"""Reversible ChAHP2 allocation to the shared nuclear H3K9me3 pool.

R-HSA-9940473 and Ahel et al. PMID 38960717. Transfer HP1beta-dependent
targeting from mouse cells to an optional accessible heterochromatin
pulse. One ADNP2, CHD4 and CBX1 equivalent per complex is an assumption,
as is assembly order. Free CHD4 excludes preassembled NuRD. Consider
only binding, without assuming ATP turnover or transcriptional output.

Reallocate 0.5 U K9-free sites to me3. At fixed free CHD4 compare
0 and 0.5 U ADNP2. Follow simple HP1beta occupancy, HP1alpha competition
and KDM4D access. Count the pair, trimer and occupied state toward
both new partners, the last two toward HP1beta and only the last
toward marked sites. No methyl groups are spent on exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb2 import beta, me3
from runs.nuclear_inventory import cell, nucleus


class ChahpContact(NucleosomeContact):
    source = "PMID 38960717. Borrow HP1beta 1/(U T) capture and 2 T dwell for all encounters."


adnp2 = cell.stock(nucleus, "free_adnp2", U)
chd4 = cell.stock(nucleus, "free_chd4", U)
pair = cell.stock(nucleus, "adnp2_chd4", U)
trimer = cell.stock(nucleus, "adnp2_chd4_cbx1", U)
occupied = cell.stock(nucleus, "chahp2_k9me3", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adnp2, chd4, pair, trimer, occupied)}
parts: tuple[Component, ...] = (
    ChahpContact(reader=adnp2, free=chd4, bound=pair).named("chahp2_pair"),
    ChahpContact(reader=pair, free=beta, bound=trimer).named("chahp2_assembly"),
    ChahpContact(reader=trimer, free=me3, bound=occupied).named("chahp2_contact"),
    *(RemodelerAccess(pool=s).named("chahp2_access_" + s.key.replace(".", "_"))
      for s in (beta, chd4, adnp2, pair, trimer)),
    *(part for s in (adnp2, chd4) for part in (
        pt.synthesis(s, 0 * U / T, source="Optional nuclear partner pulse."),
        pt.degradation(s, 0.05 / T, source="Borrow free NuRD partner lifetime of 20 T."),
    )),
)
