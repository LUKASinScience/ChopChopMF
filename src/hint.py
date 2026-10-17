"""One-line tip about FigureStyle (guide and Toolshed links), shown in the log at startup until it is dismissed."""
from chimerax.core.settings import Settings

GUIDE_URL = "https://lukasinscience.github.io/ChimeraX-FigureStyle/"
TOOLSHED_URL = "https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxfigurestyle"


class _Prefs(Settings):
    AUTO_SAVE = {"hint_hidden": False}


def _prefs(session):
    return _Prefs(session, "ChopChopMF")


def _tip(session):
    session.logger.info(
        'ChopChopMF tip: turn what you found here into a publication figure with <a href="%s">FigureStyle</a> '
        '(style templates for models and density maps, symmetry views; <a href="%s">get it from the Toolshed</a>). '
        '<a href="cxcmd:chopchop hint false">Don\'t show again</a>' % (GUIDE_URL, TOOLSHED_URL),
        is_html=True)


def show(session):
    """At startup, until the user dismisses it ("Don't show again" or `chopchop hint false`)."""
    if _prefs(session).hint_hidden:
        return
    _tip(session)


def set_shown(session, shown=True):
    """`chopchop hint true` turns the startup tip on again and shows it now."""
    _prefs(session).hint_hidden = not shown
    if shown:
        _tip(session)
    else:
        session.logger.info("ChopChopMF tip hidden.")
