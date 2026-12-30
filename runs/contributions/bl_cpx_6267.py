'Human Complex Portal CPX-6267, complex-9606.tsv line 781. NELF negative elongation factor complex. NELFE P18615 x1, NELFCD Q8IXH7 x1, NELFB Q8WX92 x1, NELFA Q9H3P2 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 37591184, 31123063, 27282391, 12612062.'

# Only fully assembled NELF prolongs the DSIF-associated polymerase pause. The two pairs
# organize chain accounting without claiming stable isolated intermediates. NELFCD denotes a
# single chain per complex.
# One NELF-bound pause holds one DSIF and one polymerase. Unproductive reversal returns the
# DSIF-associated pause and intact NELF. Assume a single ATP-dependent DSIF phosphorylation can
# instead release NELF and send that polymerase to productive elongation. The same DSIF
# recovery returns phosphate and restores a competent dimer. Additional phosphorylation sites
# and dynamic RNA interactions remain implicit.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for NELFA, NELFCD,
# NELFB, NELFE. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as pol
from runs.contributions import bl_cpx_891 as dsif
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-6267, complex-9606.tsv line 781. NELF negative elongation factor complex. NELFE P18615 x1, NELFCD Q8IXH7 x1, NELFB Q8WX92 x1, NELFA Q9H3P2 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 37591184, 31123063, 27282391, 12612062. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Pause(Component):
    source = 'One NELF-bound pause holds one DSIF and one polymerase. Unproductive reversal returns the DSIF-associated pause and intact NELF. Assume a single ATP-dependent DSIF phosphorylation can instead release NELF and send that polymerase to productive elongation. The same DSIF recovery returns phosphate and restores a competent dimer. Additional phosphorylation sites and dynamic RNA interactions remain implicit.'
    paused: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.1 / T, nonnegative=True)
    phosphorylation = parameter(1 / (U * T), nonnegative=True)
    association = cycle(
        rate=capture * paused * factor,
        per_cycle=[spend(1, paused), spend(1, factor), form(1, bound)], publish_extent=True,
    )
    reversal = cycle(
        rate=escape * bound,
        per_cycle=[spend(1, bound), form(1, paused), form(1, factor)], publish_extent=True,
    )
    resume = cycle(
        rate=phosphorylation * kinase * bound * atp / (1 * U + atp),
        per_cycle=[spend(1, bound), spend(1, atp), form(1, adp),
                   form(1, productive), form(1, spent), form(1, factor)], publish_extent=True,
    )


nelfa = cell.stock(nucleus, "free_nelfa", U)
nelfcd = cell.stock(nucleus, "free_nelfcd", U)
nelfb = cell.stock(nucleus, "free_nelfb", U)
nelfe = cell.stock(nucleus, "free_nelfe", U)
ac_pair = cell.stock(nucleus, "cpx_6267_ac_pair", U)
be_pair = cell.stock(nucleus, "cpx_6267_be_pair", U)
complete = cell.stock(nucleus, "cpx_6267_complete", U)
recovering = dsif.recovering
priming_rate = 0.25 * dsif.priming_rate
stalled = cell.stock(nucleus, "cpx_6267_bound_pause", U)
parts: tuple[Component, ...] = (
    Access(pool=nelfa).named("cpx_6267_nelfa_access"),
    synthesis(nelfa, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nelfa, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=nelfcd).named("cpx_6267_nelfcd_access"),
    synthesis(nelfcd, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nelfcd, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=nelfb).named("cpx_6267_nelfb_access"),
    synthesis(nelfb, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nelfb, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=nelfe).named("cpx_6267_nelfe_access"),
    synthesis(nelfe, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nelfe, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ac_pair).named("cpx_6267_ac_pair_access"),
    Contact(left=nelfa, right=nelfcd, joined=ac_pair).named("cpx_6267_ac_pair_contact"),
    Access(pool=be_pair).named("cpx_6267_be_pair_access"),
    Contact(left=nelfb, right=nelfe, joined=be_pair).named("cpx_6267_be_pair_contact"),
    Access(pool=complete).named("cpx_6267_complete_access"),
    Contact(left=ac_pair, right=be_pair, joined=complete,
            on_rate=0.5 / (U * T)).named("cpx_6267_complete_contact"),
    Access(pool=stalled).named("cpx_6267_stalled_access"),
    Pause(paused=dsif.stalled, factor=complete, bound=stalled, kinase=pol.active_t2b,
          productive=pol.productive, spent=recovering, atp=atp_c, adp=adp_c,
          phosphorylation=priming_rate).named("cpx_6267_pause"),
)
start: dict[Stock, Quantity] = {
    nelfa: 1 * U,
    nelfcd: 1 * U,
    nelfb: 1 * U,
    nelfe: 1 * U,
    ac_pair: 0 * U,
    be_pair: 0 * U,
    complete: 0 * U,
    stalled: 0 * U,
}
