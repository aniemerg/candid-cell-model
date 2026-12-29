"""RalA-GTP facilitates a JIP1-dependent route to nuclear FOXO4.

OPM-P11233-P98177. PMC3724631 supports RalA-dependent recruitment
of MLK3 and MKK4 on JIP1. Select an optional permissive redox cohort.
Reuse the common MKK4 phosphorylation pool and its conversion of
Thr-primed JNK to active kinase. RalA is a recruitment signal only.
PMC535088 supports JNK modification of FOXO4 at T447 and T451 and
nuclear accumulation. Group the two transfers with rapid import.

Compare RalGPS1 activity at fixed JIP1, active MLK3 and resting MKK4.
Count two phosphates on each activated MKK4 and nuclear FOXO4.
Follow CAT RNA and existing catalase supply. Borrow a positive FOXO
family response (PMC2908381) only in a CAT-responsive context. No
claim of direct human FOXO4 binding specificity or feedback to RalA.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l04_foxo3 as cat, l11_lzk as j, transcription as tx
from runs.contributions.l08_ralgps1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mlk3 import mlk3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class JipResponse(Component):
    source = (
        "Assume rapid scaffold recruitment with 1 U half-response for "
        "both RalA-GTP and available JIP1. Borrow LZK 0.5/(U² T) "
        "for each dual transfer and rapid adenylate exchange."
    )
    ral: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    jnk: Stock = reads_amount(U)
    fox: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(0.5 / (U * U * T), nonnegative=True)
    _local = kinase * ral / (1 * U + ral) * scaffold / (1 * U + scaffold)
    prime = cycle(rate=k * _local * resting * atp,
                  per_cycle=[move(1, resting, activated), move(2, atp, adp)])
    enter = cycle(rate=k * jnk * fox * atp,
                  per_cycle=[move(1, fox, nuclear), move(2, atp, adp)], publish_extent=True)


class JointCat(Component):
    source = "Assume equal FOXO weights sharing the existing 0.5 U midpoint and Pol II budget."
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    output: Flow = reads_flow(U / T)
    _combined = three + four
    induction = control(target=output, replace=ac.elongation.turnover * productive
                        * (cat.response.fraction * (1 * U)) / (actb + aldh2 + 1 * U)
                        * _combined / (_combined + 0.5 * U))


jip = cell.stock(cytosol, "redox_responsive_jip1", U)
fox = cell.stock(cytosol, "available_foxo4", U)
nuclear = cell.stock(nucleus, "foxo4_t447p_t451p", U)
parts: tuple[Component, ...] = (
    JipResponse(ral=active, scaffold=jip, kinase=mlk3, resting=j.resting, activated=j.active,
                jnk=j.jnk, fox=fox, nuclear=nuclear, atp=j.atp_c, adp=j.adp_c),
    JointCat(three=cat.foxo3, four=nuclear, productive=ac.productive, actb=tx.actb_available,
             aldh2=tx.aldh2_available, output=cat.response.transcribe),
    # Nuclear FOXO4 is now taken by two promoter contacts, the IGFBP1
    # element of l04b_igfbp1_foxo4 and the SOD2 element of
    # l04b_sod2_foxo4, so its one policy is published here with the
    # declaration. The catalase control only reads it.
    Access(pool=nuclear).named("nuclear_foxo4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (jip, fox, nuclear)}
