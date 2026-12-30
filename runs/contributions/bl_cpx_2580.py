'Human Complex Portal CPX-2580, complex-9606.tsv line 2311. Actin-related protein 2/3 complex, ARPC1B-ACTR3B-ARPC5L variant. ARPC1B O15143 x1, ARPC2 O15144 x1, ARPC3 O15145 x1, ARPC4 P59998 x1, ACTR2 P61160 x1, ARPC5L Q9BPX5 x1, ACTR3B Q9P1U1 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 26655834, 32661131.'

# The ARPC1B+ARPC5L accounting set can enter either its original ACTR3 assembly or an ACTR3B
# heptamer. Five other chains are grouped for bookkeeping. No free five-chain intermediate is
# established.
# Assume a single ATP to ADP and phosphate commitment per complex, analogous to the ACTR3
# priming proxy. After that step, pool all ACTR3B variants for filament capture, ACTB addition
# and MICAL2-dependent release. PMID 34106209, cells and purified proteins, supports distinct
# ACTR3B turnover. Paralogy supports proposed subunit combinations without resolving their
# individual rates.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume encounter limitation at 0.5 U combined input per contact. This effective law describes
# availability without establishing a binding affinity.
# Coupling the ATP cost to an explicit phosphate product closes the hydrolysis proxy. Neither
# cost nor timing is measured here.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l12_arpc5l
from runs.contributions.bl_cpx_2490 import core as core
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mical2_coro1c import free3b as destination
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-2580, complex-9606.tsv line 2311. Actin-related protein 2/3 complex, ARPC1B-ACTR3B-ARPC5L variant. ARPC1B O15143 x1, ARPC2 O15144 x1, ARPC3 O15145 x1, ARPC4 P59998 x1, ACTR2 P61160 x1, ARPC5L Q9BPX5 x1, ACTR3B Q9P1U1 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 26655834, 32661131. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.12 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    bind = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Commitment(Component):
    source = 'Assume a single ATP to ADP and phosphate commitment per complex, analogous to the ACTR3 priming proxy. After that step, pool all ACTR3B variants for filament capture, ACTB addition and MICAL2-dependent release. PMID 34106209, cells and purified proteins, supports distinct ACTR3B turnover. Paralogy supports proposed subunit combinations without resolving their individual rates.'
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activation = parameter(0.5 / (U * T), nonnegative=True)
    prime = cycle(
        rate=activation * precursor * atp,
        per_cycle=[spend(1, precursor), spend(1, atp), form(1, competent),
                   form(1, adp), form(1, pi)], publish_extent=True,
    )


accessory = l12_arpc5l.b[0]
complete = cell.stock(cytosol, "cpx_2580_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_2580_complete_access"),
    Contact(left=core, right=accessory, joined=complete).named("cpx_2580_complete_contact"),
    Commitment(precursor=complete, competent=destination, atp=atp_c,
               adp=adp_c, pi=phosphate_c).named("cpx_2580_prime"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}
