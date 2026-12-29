"""UPB-O75334-Q12756. Liprin-alpha2 captures arriving KIF1A carriers.

PMID 30021165 (Stucchi et al. 2018, Cell Rep; rat hippocampal neurons
and pull-downs, the same study l02_tanc2 cites as PMC6077247): liprin-
alpha and TANC2 bind KIF1A but do not travel with it. They act as
static scaffolds in dendritic spines that capture KIF1A-driven
dense-core vesicles, and lowering either reduced vesicle recruitment
to spines. PMID 9624153 defines the liprin family. No capture rate or
affinity was measured.

l02_tanc2 held liprin permissive and resolved the DLG4:TANC2 patch
only. Add the liprin site as a second, independent capture route for
the same moving carrier (l02_tanc2 moving) into the same retained
pool (l02_tanc2 deposited). The site is competent liprin-alpha2 from
R2SP maturation (l02_r2sp mature). A liprin holding a carrier is
unavailable to CASK (l02_r2sp cask_liprin_alpha2), and each capture
returns one KIF1A team to the pool shared with axonal VAMP2 delivery
(l12_kif1a). Whether liprin and TANC2 capture jointly or separately
is not resolved by the source, so independent sites are the assumed
case. Neuronal pulse only: every input here starts empty.

Count one liprin-alpha2, one motor team and one vesicle in the held
state. One effective ATP per transit as in l02_tanc2, spent on arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_r2sp import mature
from runs.contributions.l02_tanc2 import deposited, moving
from runs.contributions.l12_kif1a import adp_c, atp_c, motor, phosphate_c, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LiprinCapture(Component):
    source = (
        "PMID 30021165 gives the role, not the kinetics. Borrow the "
        "l02_tanc2 DLG4:TANC2 patch values unchanged so the two "
        "scaffolds differ by supply alone: arrival at 1/(U U T) with a "
        "1 U track half-scale and 1 T local deposition. Liprin and the "
        "motor team are returned on deposition. Illustrative values."
    )
    moving: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    team: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    travel = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    arrive = cycle(rate=travel * moving * atp * scaffold * tracks / (tracks + 1 * U),
                   per_cycle=[move(1, moving, held), spend(1, scaffold),
                              move(1, atp, adp), form(1, pi)])
    deposit = cycle(rate=release * held,
                    per_cycle=[move(1, held, deposited), form(1, scaffold), form(1, team)],
                    publish_extent=True)


held = cell.stock(cytosol, "ppfia2_kif1a_dcv", U)
parts: tuple[Component, ...] = (
    LiprinCapture(moving=moving, scaffold=mature, held=held, deposited=deposited, team=motor,
                  tracks=polymer, atp=atp_c, adp=adp_c, pi=phosphate_c).named("l01b_ppfia2_kif1a_capture"),
)
# Compare retained vesicles, CASK-bound liprin and terminal VAMP2 across
# PPFIA2 supply at matched vesicle, motor and TANC2 input.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {held: 0 * U}
