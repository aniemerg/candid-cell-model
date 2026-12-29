"""UPB-Q5JTW2-Q5VT06. CEP350 holds CEP78 at the mother centriole.

PMID 34259627 (Goncalves et al. 2021, EMBO Rep; RPE1 and patient
fibroblasts). CEP350 recruits CEP78 to the mother centriole. There
CEP78 acts with the EDD-DYRK2-DDB1-VPRBP ligase to lower CP110, and
cells without CEP78 keep more centrosomal CP110 and ciliate less.
PMID 27246242 (Hossain et al. 2017, EMBO Rep) reports the opposite
sign, CEP78 inhibiting that ligase, in a centriole duplication
setting. Follow the CEP350 record. PMID 27588451 is a genetics
report and is not used.

Retention on centriolar CEP350 sets how much CEP78 is at the site
where free CP110 is tagged. Active cytosolic UBR5 of l05_ubr5 stands
for the EDD catalytic subunit. The tagged chain joins the existing
tagged CP110 of l03_neurl4, so one delivery and one proteasome step
serve the NEURL4, cyclin F and CEP78 routes. Less free CP110 means
fewer recapped mothers in l12_cep97 and more sites for NPHP5.

Mobile CEP78 and UBR5 are supplied inputs, absent by default. Compare
recapping and free CP110 as centriolar CEP350 varies at matched CEP78,
UBR5 and donor. Set activity to zero to remove the disputed sign.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l01_cep19 import pair
from runs.contributions.l03_neurl4 import tagged
from runs.contributions.l05_ubr5 import active
from runs.contributions.l09_fem1a import donor
from runs.contributions.l12_cep350 import local
from runs.contributions.l12_cp110 import cp110
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotherCentrioleCep78(Component):
    source = (
        "PMID 34259627, qualitative. No rate or affinity was taken "
        "from it. Assumed on the illustrative U, T scale: CEP350 is "
        "read, free or FOP-bound, and not held, so its tubule role in "
        "l12_cep350 and CEP19 capture in l01_cep19 are unchanged. Site "
        "capacity is unresolved. 1 T unit encounter and 2 T residence. "
        "Borrow the SPOP and UBR5 tagging scale of 1/(U² T) with one "
        "donor package per CP110. Centriolar CEP78 is a required "
        "adaptor, half effective at 1 U. UBR5 and CEP78 are retained. "
        "The fixed activity absorbs DYRK2, DDB1 and VPRBP, chain "
        "extension and the encounter at the centriole."
    )
    mobile: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    centriolar: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    recruit = flow(source=mobile, target=centriolar,
                   rate=capture * mobile * (scaffold + paired), publish_total=True)
    leave = flow(source=centriolar, target=mobile, rate=off * centriolar)
    tag = cycle(rate=activity * ligase * client * package * centriolar / (half + centriolar),
                per_cycle=[move(1, client, tagged), spend(1, package)], publish_extent=True)


mobile = cell.stock(cytosol, "mobile_cep78", U)
centriolar = cell.stock(cytosol, "centriolar_cep78", U)
parts: tuple[Component, ...] = (
    MotherCentrioleCep78(mobile=mobile, scaffold=local, paired=pair, centriolar=centriolar,
                         ligase=active, client=cp110, package=donor,
                         tagged=tagged).named("l12_cep78_cep350_mother"),
)
# Mobile plus centriolar CEP78 is fixed. Each tagged chain is counted once
# in the CP110 balance of l03_neurl4. Measured hepatocyte CEP350 (PMID
# 35579278: 3.92e3 copies per cell) is a whole-cell total. As in l12_cep350
# it cannot set the local amount in U.
start: dict[Stock, Quantity] = {mobile: 0 * U, centriolar: 0 * U}
