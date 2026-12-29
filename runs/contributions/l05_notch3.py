"""R-HSA-9017835, PMID 20801121. Human esophageal epithelial
evidence supports CSL-dependent NOTCH3 induction by NICD1.
Resolve MAML1 as representative of mutually alternative coactivators.
For a transition from low signaling assume free repressor-competent
RBPJ can switch partners upon NICD1 import. No stripping of occupied
promoters. Pool import with ternary capture. After dissociation
send NICD1 to FBXW7 eligibility, preserving one domain per cleavage.
Borrow APH1A transit, 1/T unit association and 2 T residence.
For small promoter pulses borrow l07_cdh1 residual Pol II weighting
and effective 1 T processing and export delays."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs import accessibility as ac
from runs.nuclear_inventory import nucleus
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l09_aph1a import domain, eligible
from runs.contributions.l07_ptov1 import rbpj
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_cdh1 import OccupiedCadherin


class NicdCapture(Component):
    source = __doc__
    maml: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    rbpj: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(domain, capacity=ceiling * domain, grant=proportional)
    partition = share(complexed, capacity=ceiling * complexed, grant=proportional)
    entry = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=entry * domain * rbpj * maml,
                    per_cycle=[spend(1, domain), spend(1, rbpj), spend(1, maml), form(1, complexed)])
    expire = cycle(rate=release * complexed,
                   per_cycle=[spend(1, complexed), form(1, eligible), form(1, rbpj), form(1, maml)])
    dock = cycle(rate=binding * complexed * vacant,
                 per_cycle=[spend(1, complexed), spend(1, vacant), form(1, bound)])
    leave = cycle(rate=release * bound,
                  per_cycle=[spend(1, bound), form(1, complexed), form(1, vacant)])
    process = flow(source=precursor, target=mature, rate=transit * precursor)
    export = flow(source=mature, target=message, rate=transit * mature, publish_total=True)


maml = cell.stock(nucleus, "available_maml1", U)
complexed = cell.stock(nucleus, "nicd1_rbpj_maml1", U)
vacant = cell.stock(nucleus, "notch3_vacant", U)
bound = cell.stock(nucleus, "notch3_bound", U)
precursor = cell.stock(nucleus, "notch3_precursor", U)
mature = cell.stock(nucleus, "notch3_mature", U)
message = cell.stock(cytosol, "notch3_message", U)
inactive = cell.stock(cytosol, "notch3_inactive", U)
engaged = cell.stock(cytosol, "notch3_engaged", U)
protein = cell.stock(cytosol, "notch3_protein", U)
reaction = NicdCapture(
    maml=maml,
    complexed=complexed,
    vacant=vacant,
    bound=bound,
    precursor=precursor,
    mature=mature,
    message=message,
    inactive=inactive,
    engaged=engaged,
    protein=protein,
    domain=domain,
    eligible=eligible,
    rbpj=rbpj,
)
parts: tuple[Component, ...] = (reaction, 
    OccupiedCadherin(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available, rna=precursor).named("notch3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("notch3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("notch3_translation"),
    # Ternary capture here and NCOR displacement (l04_rbpj_ncor) both draw MAML1.
    RemodelerAccess(pool=maml).named("available_maml1_access"),
)
start: dict[Stock, Quantity] = {
    maml: 0 * U,
    complexed: 0 * U,
    vacant: 0 * U,
    bound: 0 * U,
    precursor: 0 * U,
    mature: 0 * U,
    message: 0 * U,
    inactive: 0 * U,
    engaged: 0 * U,
    protein: 0 * U,
}
