"""P55103. eLife 11:e78197 reports weak type II receptor binding
and ALK7-dependent activin C signaling. Select the mature beta-C
homodimer and ActRIIA with ALK7, excluding activin AC. Test whether
short initial residence limits engagement of available ALK7.

Compare dual SMAD2 transfer and activin B recruitment at matched
receptor levels as activin C varies. One ligand dimer and one
ACVR2A pair per capture, one ALK7 pair added on commitment, two
activation phosphates retained and two more per SMAD2 output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_acvr1c import AlkSevenSignal, two, one, smad2, dual, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActivinCRecruitment(Component):
    source = "Assume irreversible ALK7 capture over the pulse with activin B unit encounter scale."
    captured: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    rate = parameter(1 / (U*T), nonnegative=True)
    recruit = cycle(rate=rate * captured * kinase, per_cycle=[move(1, captured, poised), spend(1, kinase)],
                    publish_extent=True)


ligand, captured, poised, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_activin_c", "activin_c_actriia", "activin_c_actriia_alk7", "activin_c_actriia_alk7_p",
))
parts: tuple[Component, ...] = (
    # A 1 T initial residence allows escape unlike the stable activin B
    # comparison. No mapping of isolated ectodomain Kd to receptor pairs.
    SkaPairing(first=ligand, second=two, pair=captured, off=1/T).named("activin_c_capture"),
    ActivinCRecruitment(captured=captured, kinase=one, poised=poised),
    AlkSevenSignal(poised=poised, active=active, substrate=smad2, product=dual,
                   donor=atp_c, spent=adp_c).named("activin_c_signal"),
    Access(pool=one).named("alk7_pair_access"),
    Access(pool=captured).named("activin_c_capture_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
