"""A mobile CEP290 pulse partitions before NPHP5 or cap capture.

O15078. PMID 18772192 supports PCM1 association and centriolar
satellite localization. PMID 18694559 supports CP110 association.
Use the same unoccupied PCM1 slots as C2CD3 and provide separate
empty distal positions. Compare BBS2 entry and cap assembly as the
satellite supply varies with fixed CEP290. Count mobile, satellite,
vacant CEP290, NPHP5-bound and both cap states once. Each distal
state retains one position. Supply positions only for the new pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_nphp5 import sites
from runs.contributions.l12_c2cd3_capture import MotherRecruitment, slots, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cep290Targeting(MotherRecruitment):
    source = (
        "Transfer C2CD3 partition kinetics to CEP290. Assume one PCM1 "
        "slot per localized equivalent, 1 U microtubule half-effect, "
        "1 T satellite residence and 1 T unit encounter at the base. "
        "Assume stable installation during the pulse. Only unbound "
        "mobile CEP290 installs. No obligatory satellite intermediate."
    )


free, satellite, position = (cell.stock(cytosol, name, U) for name in
                             ("mobile_cep290", "satellite_cep290", "vacant_distal_cep290_position"))
parts: tuple[Component, ...] = (
    Cep290Targeting(free=free, slots=slots, satellite=satellite, tracks=polymer,
                    mother=position, seeded=sites),
)
start: dict[Stock, Quantity] = {free: 0 * U, satellite: 0 * U, position: 0 * U}
