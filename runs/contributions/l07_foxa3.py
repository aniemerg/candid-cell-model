"""P55318. PMID 11546810 supports Foxa3-dependent hepatic Glut2
expression in fasted mice. doi:10.1002/hep.32589 discusses human
candidate sites. Represent promoter competence by an effective
FOXA3 contact, without assigning direct pioneer activity. Allow
0.001 U background weight only for the hepatic comparison.

Use the existing basolateral GLUT2 inventory for the sinusoidal
face in this context. Leave intestinal input off, galactose absent
and preloaded GLUT2 zero. Compare FOXA3 pulses at fixed glucose
gradient. Follow glucose available to hexokinases. Each site holds
one factor, each completed chain contributes one transporter with
rapid ER targeting and maturation assumed. Preserve GLUT2 supply
and loss ownership. Exchange conserves glucose across both sides.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, external, flow, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr, l08_glut2 as g
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l08_trarg1 import glucose, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Glut2Site(PromoterBinding):
    source = "Use AFP open-dependent 1/(U T) recruitment and 2 T mean residence."


class Glut2Output(MNTTemplate):
    source = "Assume one rapidly exported SLC2A2 transcript per responsive completion."


class Glut2Insertion(Component):
    source = "Borrow one T for membrane delivery after translation. Keep constitutive rate."
    precursor: Stock = reads_amount(U)
    target_supply: Flow = reads_flow(U / T)
    speed = parameter(1 / T, nonnegative=True)
    consume = flow(source=precursor, target=external("glut2_maturation"), rate=speed * precursor)
    insert = control(target=target_supply, replace=target_supply.baseline + speed * precursor)


class HepaticGlucose(Component):
    source = (
        "Borrow GLUT2 2-deoxyglucose Km of 17.1 mM in oocytes "
        "(PMID 1420159) as a glucose proxy at 1 mM/U. Match "
        "galactose 1/T turnover and equal effective volumes. "
        "Set permission to one only for glucose-only comparison."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    permission = parameter(0, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(17.1 * U, within=(0.001, 1000))
    _speed = permission * turnover * carrier / (km + cyt + bath)
    inward = flow(source=bath, target=cyt, rate=_speed * bath, publish_total=True)
    outward = flow(source=cyt, target=bath, rate=_speed * cyt, publish_total=True)


factor, vacant, bound = (
    cell.stock(nucleus, key, U) for key in ("foxa3", "slc2a2_available", "slc2a2_foxa3")
)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "slc2a2_" + key, U) for key in ("mrna", "inactive", "ribosomes", "precursor")
)
supply, = (p for p in g.parts if isinstance(p, pt.Synthesis) and p.protein.key == g.carrier.key)
parts: tuple[Component, ...] = (
    Glut2Site(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    Glut2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("slc2a2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_slc2a2"),
    Glut2Insertion(precursor=precursor, target_supply=supply.produce),
    HepaticGlucose(carrier=g.carrier, cyt=glucose, bath=outside),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, vacant, bound, message, inactive, engaged, precursor)
}
