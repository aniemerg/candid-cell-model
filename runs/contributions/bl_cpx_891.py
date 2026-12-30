'Human Complex Portal CPX-891, complex-9606.tsv line 280. DSIF transcription elongation factor complex. SUPT5H O00267 x1, SUPT4H1 P63272 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19860741, 26496610, 9450929, 31123063.'

# One processed SUPT4H1 can associate with one SUPT5H. Assume rapid nuclear availability of
# that cohort only, without inferring a requirement for the N-terminal modification. The
# processing pathway retains sole ownership of SUPT4H1 synthesis and turnover.
# Assume a subset of promoter-proximal pauses can reversibly recruit DSIF before another
# release or capping step. Each ATP-dependent release transfers one phosphate to DSIF and
# yields one productive polymerase. Track DSIF separately through an effective delay for
# elongation and phosphate removal. Reuse T2b activity from l07_cdk9 and the illustrative 1 U
# ATP midpoint from l07_ell_sec. The distinct RNA-capping cohort in l04_rngtt remains implicit
# in DSIF accounting.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for SUPT5H. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as pol
from runs.contributions.bl_nta_supt4h1 import client as supt4h1_client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-891, complex-9606.tsv line 280. DSIF transcription elongation factor complex. SUPT5H O00267 x1, SUPT4H1 P63272 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 19860741, 26496610, 9450929, 31123063. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Pause(Component):
    source = 'Assume a subset of promoter-proximal pauses can reversibly recruit DSIF before another release or capping step. Each ATP-dependent release transfers one phosphate to DSIF and yields one productive polymerase. Track DSIF separately through an effective delay for elongation and phosphate removal. Reuse T2b activity from l07_cdk9 and the illustrative 1 U ATP midpoint from l07_ell_sec. The distinct RNA-capping cohort in l04_rngtt remains implicit in DSIF accounting.'
    paused: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.2 / T, nonnegative=True)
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
                   form(1, productive), form(1, spent)], publish_extent=True,
    )
    phosphate: Stock = reads_amount(U)
    recovery = parameter(0.1 / T, nonnegative=True)
    reset = cycle(
        rate=recovery * spent,
        per_cycle=[spend(1, spent), form(1, factor), form(1, phosphate)], publish_extent=True,
    )


supt4h1 = supt4h1_client.processed
supt5h = cell.stock(nucleus, "free_supt5h", U)
complete = cell.stock(nucleus, "cpx_891_complete", U)
recovering = cell.stock(nucleus, "cpx_891_recovering_dsif", U)
priming_rate = 0.3 / (U * T)
stalled = cell.stock(nucleus, "cpx_891_bound_pause", U)
parts: tuple[Component, ...] = (
    Access(pool=supt5h).named("cpx_891_supt5h_access"),
    synthesis(supt5h, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(supt5h, 0.1 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=complete).named("cpx_891_complete_access"),
    Contact(left=supt4h1, right=supt5h, joined=complete).named("cpx_891_complete_contact"),
    Access(pool=stalled).named("cpx_891_stalled_access"),
    Pause(paused=pol.paused, factor=complete, bound=stalled, kinase=pol.active_t2b,
          productive=pol.productive, spent=recovering, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
          phosphorylation=priming_rate).named("cpx_891_pause"),
)
start: dict[Stock, Quantity] = {
    supt5h: 0.5 * U,
    complete: 0 * U,
    recovering: 0 * U,
    stalled: 0 * U,
}
