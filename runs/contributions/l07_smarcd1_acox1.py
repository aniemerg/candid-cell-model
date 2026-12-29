"""SMARCD1-containing cBAF enables a hepatic ACOX1 increment.

Q96GM5 PMID 18680712 supports PGC-1alpha-dependent BAF60a recruitment
to PPARalpha sites and Acox1 induction in hepatocyte models. Transfer
to human only in a permissive liver context. Assume ligand and RXR
available, select the shared activated PGC-1alpha and ARID1A-BRG1
cBAF containing one SMARCD1. Test a local ATP-dependent opening
after docking. Other activation routes remain in basal ACOX1 supply.

At 0.001 U sites vary SMARCD1 with no prebuilt motors. Follow TFF1
motor availability, ACOT4 import and peroxide production. One primed
or docked site holds one receptor and coactivator, docked also holds
one motor. Release the motor after one effective ATP hydrolysis.
Each newly translated chain uses one PEX5 and joins l06_acox1_cut's
full-length chain equivalents. No additional basal input or loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_cbaf_motor as baf, l08_pts1 as pts, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_catalase import acox1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_pgc1a import product
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class OxidaseOpening(Component):
    source = "Borrow cBAF opening scale 0.4/T at unit ATP, 1 T active dwell as for TFF1."
    docked: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(0.4 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    open_site = cycle(rate=rate * docked * atp,
                      per_cycle=[move(1, docked, active), form(1, motor), move(1, atp, adp), form(1, pi)])
    release = cycle(rate=off * active,
                    per_cycle=[move(1, active, vacant), form(1, receptor), form(1, partner)])


class OxidaseImport(Component):
    source = "Q15067. Borrow PTS1 ACOT4 capture, docking and release. Assume rapid FAD loading."
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=k * cargo * carrier, per_cycle=[move(1, cargo, loaded), spend(1, carrier)])
    dock = cycle(rate=k * loaded * site, per_cycle=[move(1, loaded, held), spend(1, site)])
    enter = cycle(rate=delivery * held, per_cycle=[move(1, held, retained), form(1, enzyme)])


class OxidaseContact(BAF45Binding):
    source = "Assume PGC-1alpha then cBAF capture with 1/(U T) association and 2 T dwell."


site, bound, primed, docked, active = nuclear = tuple(cell.stock(nucleus, "acox1_" + key, U) for key in (
    "ppre", "ppara", "ppara_pgc1a", "ppara_pgc1a_cbaf", "productive",
))
message, inactive, busy, chain, loaded, held = cyt = tuple(cell.stock(cytosol, "acox1_" + key, U) for key in (
    "mrna", "inactive", "ribosomes", "precursor", "pex5", "pex5_on_site",
))
motor = baf.active["a"]
parts: tuple[Component, ...] = (
    PromoterBinding(free=receptor, vacant=site, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("acox1_ppara_binding"),
    OxidaseContact(scaffold=bound, partner=product, assembled=primed).named("acox1_add_pgc"),
    OxidaseContact(scaffold=primed, partner=motor, assembled=docked).named("acox1_add_cbaf"),
    *(RemodelerAccess(pool=s).named(f"acox1_site_access_{i}") for i, s in enumerate((bound, primed, docked))),
    OxidaseOpening(docked=docked, active=active, motor=motor, receptor=receptor, partner=product,
                   vacant=site, atp=baf.atp_c, adp=baf.adp_c, pi=baf.phosphate_c),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=message).named("acox1_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("acox1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_acox1"),
    OxidaseImport(cargo=chain, carrier=pts.pex5, loaded=loaded, site=pts.available,
                  held=held, retained=pts.retained, enzyme=acox1),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
