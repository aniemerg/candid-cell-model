"""Q6NZY7. PMID 11584266 shows inhibition of BORG3 septin
binding by active CDC42. PMID 12446710 reports binding to SEPT6/7
heterodimers but not individual chains. Represent inhibition as
mutual exclusion, with one BORG3 per dimer and fixed septin nucleotide
occupancy. Use soluble dimers only, separate from transition-zone
SEPT2 sites. Keep intact CDC42-GTP on release.

At equal active CDC42 and BORG3 vary SEPT7 input. Compare PAK3 and
Arp2/3 recruitment with the competing CDC42EP2 route. Count both
occupied states toward BORG3 and count one of each septin in the
free and occupied pair. No septin polymer growth inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cdc42ep2 import EffectorBuffer
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SeptinPair(Component):
    source = (
        "Assume stable dimerization with 1 T encounters at unit inputs. "
        "Use the CDC42EP2 binding scale for both BORG3 partners with "
        "2 T residence and room for two unit demands per T."
    )
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    borg: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(borg, capacity=limit * borg, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=bind * six * seven, per_cycle=[move(1, six, pair), spend(1, seven)])


class SeptinBinding(EffectorBuffer):
    source = "Use the paired septin in the reversible partner port, without hydrolysis."


six, seven, pair, borg, occupied, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_sept6", "available_sept7", "sept6_sept7", "available_cdc42ep5",
        "cdc42_gtp_cdc42ep5", "sept6_sept7_cdc42ep5",
    )
)
parts: tuple[Component, ...] = (
    SeptinPair(six=six, seven=seven, pair=pair, borg=borg),
    EffectorBuffer(switch=gtp, effector=borg, bound=occupied).named("borg3_cdc42"),
    SeptinBinding(switch=pair, effector=borg, bound=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
