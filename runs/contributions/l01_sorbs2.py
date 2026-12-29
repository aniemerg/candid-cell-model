"""Compare WRC assembly and endophilin recruitment at fixed ArgBP2.

Use free WAVE2 before ABI1 assembly and mobile SYNJ1 before pit
capture. Each occupied scaffold retains one partner. Treat this as
a short exchange pulse without inferring ubiquitin-dependent loss
or transferring hepatocyte half-lives to neuronal isoforms.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_wasf2 import wave
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_synj1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArgBinding(SkaPairing):
    source = (
        "PMC547834 ArgBP2/nArgBP2 SH3-region binding to WAVE and "
        "synaptojanin isoforms. Assume a limiting single accessible "
        "contact per scaffold, excluding simultaneous partner activity "
        "until release. Borrow WRC 1/(U T) capture and 0.5/T release."
    )


free, held_wave, held_synj = states = tuple(cell.stock(cytosol, name, U) for name in
    ("available_nargbp2", "nargbp2_wasf2", "nargbp2_synj1"))
parts: tuple[Component, ...] = (
    Access(pool=wave).named("mobile_wasf2_access"),
    Access(pool=free).named("nargbp2_access"),
    ArgBinding(first=free, second=wave, pair=held_wave).named("nargbp2_wave"),
    ArgBinding(first=free, second=active, pair=held_synj).named("nargbp2_synj"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
