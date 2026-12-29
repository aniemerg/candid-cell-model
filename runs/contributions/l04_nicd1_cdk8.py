"""MAML-bound NICD1 recruits the CDK8 module, which licenses its loss.

Reactome R-HSA-1912393 (release 99, nucleoplasm): MAML in complex
with NICD1 recruits CDK8 with cyclin C. Fryer, White and Jones 2004
(Mol Cell 16:509, PMID 15546612), human cell and in vitro assays:
Mastermind recruits CycC:CDK8, which phosphorylates the NOTCH1
intracellular domain in its TAD and PEST regions and couples
activation to FBXW7-dependent turnover. Used for direction and
order. No rate or site count is taken.

Already present. NICD1:RBPJ:MAML ternaries (l05_notch3, l07_maml2,
l07_maml3) expire at a fixed 0.5/T straight into the FBXW7-eligible
pool of l09_aph1a, with kinase and ATP implicit. The CDK8 kinase
module is one nuclear pool (l07_mediator, assembled in l04_med12)
that otherwise attaches to core Mediator and marks SMAD linkers.

Model. A free ternary binds one kinase module. The engaged unit
either separates intact or, with one ATP to ADP, releases
phosphorylated NICD1 as FBXW7-eligible and returns RBPJ, its MAML
and the module. The older expiry stays as the basal, kinase-implicit
route, so this file adds the CDK8-dependent increment.

What limits. Ternary is scarce at promoter scale and the 0.5 U
module is in excess, so module amount sets the added exit rate.
Raising it shortens ternary lifetime: fewer units reach the NOTCH3,
HES1 and HEY1 promoters and more NICD1 reaches SCF-FBXW7. Core
Mediator holding the module, or MED13 loss, lowers recruitment and
prolongs signaling. Each engaged unit is one module withheld from
Mediator. Count engaged units once in NICD1, RBPJ, MAML and module
totals.

Assumed. One tracked phosphate per NICD1, with sites collapsed.
Recruitment is on free ternary only: promoter-bound units are
shielded for their residence, an underestimate of the measured
promoter recruitment. Equal values for MAML1, MAML2 and MAML3.
MAMLD1 is not resolved and is unknown, not zero. Silent without
released NICD1. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_notch3 as n, l07_maml2 as two, l07_maml3 as three
from runs.contributions.l07_mediator import ckm
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus


class KinaseModuleRecruitment(Component):
    source = (
        "R-HSA-1912393, PMID 15546612. One module per ternary. Borrow "
        "the 1/(U T) contact and 2 T residence the ternary has at "
        "promoters, and the l09_smad_linker CDK8 scale of 1/T at 1 U "
        "ATP for the transfer. The module is retained and returned."
    )
    ternary: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    rbpj: Stock = reads_amount(U)
    maml: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=association * ternary * module,
        per_cycle=[spend(1, ternary), spend(1, module), form(1, engaged)], publish_extent=True,
    )
    separate = cycle(
        rate=release * engaged,
        per_cycle=[spend(1, engaged), form(1, ternary), form(1, module)],
    )
    license = cycle(
        rate=transfer * engaged * atp,
        per_cycle=[spend(1, engaged), move(1, atp, adp), form(1, eligible), form(1, rbpj),
                   form(1, maml), form(1, module)],
        publish_extent=True,
    )


engaged = tuple(cell.stock(nucleus, f"nicd1_rbpj_maml{i}_cdk8_module", U) for i in (1, 2, 3))
# Separation and licensing both draw each engaged pool, owned here. The
# ternaries keep their policies with their owners and the module takes
# its one policy in l07_mediator.
parts: tuple[Component, ...] = tuple(part for label, ternary, maml, held in (
    ("maml1", n.complexed, n.maml, engaged[0]),
    ("maml2", two.assembled, two.maml, engaged[1]),
    ("maml3", three.assembled, three.maml, engaged[2]),
) for part in (
    KinaseModuleRecruitment(ternary=ternary, module=ckm, engaged=held, atp=atp_c, adp=adp_c,
                            eligible=n.eligible, rbpj=n.rbpj, maml=maml).named(f"l04_nicd1_{label}_cdk8"),
    RemodelerAccess(pool=held).named(f"l04_nicd1_{label}_cdk8_access"),
))
start: dict[Stock, Quantity] = {s: 0 * U for s in engaged}
