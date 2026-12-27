"""A marker that attaches the first time the filament is large enough while its end is free.

Written from published declarations alone. The skeleton and exchange files are unchanged.
"""

from cellmodel import (
    Component,
    Follows,
    PublishedFlag,
    Stock,
    Subject,
    U,
    choice,
    event,
    no_effect_on,
    nothing,
    open_question,
    parameter,
    published,
    reads_amount,
    reads_flag,
    role,
)


class Marker(Component):
    source = "Chapter 17. The marker, its threshold and its rules are fictional."

    marker: Subject = role("marker")
    end: Subject = role("fast-growing end", follows=Follows.POSITION)
    capped: PublishedFlag = reads_flag()
    size: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)

    holder = published(choice(on=marker, one_of=(nothing, end)))  # free, or on this end
    threshold = parameter(5.5 * U)

    attach = event(
        when=holder.is_(nothing) & (size >= threshold) & ~capped,  # the first time all are true
        sets=[holder.to(end)],
        record_time=True,
        publish_history=True,
    )

    terms = no_effect_on(
        capped,
        size,
        supply,
        text="The marker does not affect exchange or capping. A later cap does not displace it.",
    )
    retention = open_question(
        "If the filament disappears, is the marker retained or released?", about=[holder]
    )
