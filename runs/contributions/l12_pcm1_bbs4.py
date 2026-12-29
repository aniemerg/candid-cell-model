"""UPB-Q15154-Q96RK4. BBS4 brings dispersed PCM1 to the satellites.

PMID 15107855 (Kim et al. 2004, Nat Genet 36:462; cultured mammalian
cells). BBS4 binds PCM1 and the p150-glued subunit of dynactin, and
BBS4 silencing mislocalizes PCM1 and releases centrosomal microtubule
anchoring. l01_bbs4_satellite already binds free BBS4 to a clustered
PCM1 site and then to dynactin, and stops before travel. Add the
distinct delivery step: free BBS4 captures a dispersed PCM1 site and
the pair arrives as the existing satellite pcm1_bbs4 state.

The existing 2 T release in l01_bbs4_satellite then returns BBS4 and
leaves a vacant clustered site, so BBS4 acts as a reusable adaptor.
Every cargo route that competes for l12_c2cd3_capture.slots sees more
sites when free BBS4, dynactin and tracks are present. With no free
BBS4, the default, l06_pcm1_supply and l01_cep20_pcm1 are unchanged.
Their remainder now means clustering independent of FOR20 and BBS4.

Compare vacant satellite sites and C2CD3 or CEP290 satellite occupancy
as free BBS4 varies at matched dispersed PCM1, dynactin and polymer.
PMID 12403812 and PMID 14520415 describe PCM1 granules and are used
by l06_pcm1_supply. PCM1 supply and loss stay with that module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_bbs4_satellite import bound
from runs.contributions.l01_bbs5 import four
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_talpid3 import remote


class AdaptorDelivery(Component):
    source = (
        "PMID 15107855, qualitative dependence only. No rate measured. "
        "Assumed on the illustrative U, T scale: borrow the 1/(U T) "
        "dispersed-site capture of l01_cep20_pcm1 and the 1 U track and "
        "dynactin half effects of l06_pcm1_supply. At 1 U of each input "
        "this gives 0.25/T, above the 0.1/T route without BBS4, in the "
        "direction of the silencing result. Dynactin is read, not held. "
        "The fixed read absorbs dynein engagement, release on arrival "
        "and motor ATP use. One BBS4 per PCM1 site equivalent."
    )
    dispersed: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    half_tracks = parameter(1 * U, within=(0.001, 1000))
    half_motor = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=capture * dispersed * adaptor * tracks / (half_tracks + tracks) * motor / (half_motor + motor),
        per_cycle=[spend(1, dispersed), spend(1, adaptor), form(1, delivered)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    AdaptorDelivery(dispersed=remote, adaptor=four, tracks=polymer, motor=dynactin,
                    delivered=bound).named("l12_pcm1_bbs4_delivery"),
)
# Dispersed, vacant and cargo-held PCM1 sites keep one balance, as do free,
# satellite-held and coat BBS4. All stocks are declared, started and
# shared by their owners. No new stock.
start: dict[Stock, Quantity] = {}
