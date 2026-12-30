"""A partial processome cohort can capture 47S while lacking the
MPP10 module. Count retained RNA in the intermediate and all later
U3 sets. Completed complexes enter the common MTR4 pathway.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_utpa import captured
from runs.contributions.l07_sl1 import pre_rrna
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Mpp10Module(Component):
    source = (
        "PMID 12655004 human heterotrimer reconstitution and U3 association "
        "in large RNPs. One IMP3 (Q9NV31) and IMP4 per MPHOSPH10. Model "
        "concerted assembly and preferential retention upon incorporation. "
        "No contact with isolated U3. Assume one T per step at unit "
        "inputs like l04_utpa and no dissociation during early processing."
    )
    scaffold: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    formation = parameter(1 / (U * U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=formation * scaffold * third * fourth,
                     per_cycle=[move(1, scaffold, trimer), spend(1, third), spend(1, fourth)])
    load = cycle(rate=encounter * partial * transcript,
                 per_cycle=[move(1, partial, waiting), spend(1, transcript)])
    recruit = cycle(rate=encounter * waiting * trimer,
                    per_cycle=[move(1, waiting, complete), spend(1, trimer)], publish_extent=True)


mpp10, imp3, imp4, trimer, partial, waiting = (
    cell.stock(nucleus, name, U) for name in (
        "free_mphosph10", "free_imp3_q9nv31", "free_imp4", "mphosph10_imp3_imp4",
        "u3_sets_before_mpp10_module", "u3_47s_waiting_mpp10_module",
    )
)
parts: tuple[Component, ...] = (
    Mpp10Module(scaffold=mpp10, third=imp3, fourth=imp4, trimer=trimer,
                partial=partial, transcript=pre_rrna, waiting=waiting, complete=captured),
    *(rule for s, name in ((mpp10, "mphosph10"), (imp3, "imp3_q9nv31"), (imp4, "imp4")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional free nuclear subunit arrival."),
        degradation(s, 0.1 / T, source="Borrow unassembled NOL11 loss."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mpp10, imp3, imp4, trimer, partial, waiting)}


# IMP4 (UniProt Q96G21, GO:0042134) supplies the nucleus pool read by Mpp10Module.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "IMP4", imp4, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# MPHOSPH10 (UniProt O00566, GO:0032040) supplies the nucleus pool read by Mpp10Module.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_mphosph10 = measured_lifetime("MPHOSPH10", mpp10)
parts = life_mphosph10.renew(parts)
start.update(life_mphosph10.start)
expression_birth_mphosph10 = expression_sources.replace_supply(
    parts, "MPHOSPH10", life_mphosph10.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth_mphosph10.parts
start.update(expression_birth_mphosph10.start)
