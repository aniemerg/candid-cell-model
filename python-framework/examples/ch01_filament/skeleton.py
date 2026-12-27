"""How the membrane skeleton associates with a filament, binds adducin and caps the end."""

from cellmodel import (
    Component,
    Follows,
    Subject,
    T,
    choice,
    event,
    flag,
    held,
    nothing,
    open_question,
    published,
    role,
)


class Skeleton(Component):
    source = (
        "Record CPX-2638 for alpha-beta adducin supports binding to the spectrin-actin assembly "
        "and capping of the fast-growing end. Both waiting times are invented for teaching."
    )

    filament: Subject = role("actin filament")
    end: Subject = role("fast-growing end", of=filament, follows=Follows.POSITION)
    spectrin: Subject = role("spectrin")
    adducin: Subject = role("adducin assembly")

    partner = choice(on=spectrin, one_of=(nothing, filament))
    bound = flag(on=adducin)  # adducin is available exactly when unbound
    capped = published(flag(on=end))  # readable at every instant, including the one it changes

    associate = event(
        after=held(partner.is_(nothing), 1 * T),  # nearby and separate for 1 T
        sets=[partner.to(filament)],
    )
    bind_adducin = event(
        when=partner.is_(filament) & ~bound,  # at once, including at the start
        sets=[bound.to(True)],
    )
    cap = event(
        after=held(bound & partner.is_(filament), 1 * T, follows=bound),  # this binding, unbroken
        sets=[capped.to(True)],
    )

    departures = open_question(
        "If adducin or spectrin departs, what happens to a completed cap?", about=[capped]
    )
