import math
import os


def _getScalingFactor():
    # Optional scaling of all fonts, for HiDPI screens where the size of the
    # text is not right (e.g., under Wayland). GTBURST_SCALING is a
    # multiplicative factor on the default font sizes
    # (e.g. GTBURST_SCALING=2 doubles the size of the text)
    scaling = os.environ.get("GTBURST_SCALING", "").strip()
    if scaling == "":
        return 1.0
    try:
        factor = float(scaling)
        if not math.isfinite(factor) or factor <= 0:
            raise ValueError
    except ValueError:
        print("WARNING: invalid GTBURST_SCALING=%s (must be a positive number). Ignoring it." % scaling)
        return 1.0
    return factor


SCALINGFACTOR                 = _getScalingFactor()

# The sizes are scaled explicitly (and not through 'tk scaling'), because Tk
# built with Xft ignores 'tk scaling' for fonts
_size                         = max(1, int(round(12 * SCALINGFACTOR)))

#Font definitions
LABELFONT                     = ("Times", _size, "bold")
NORMALFONT                    = ("Times", _size)
COMMENTFONT                   = ("Times", _size)


def scaleTkDefaultFonts(root):
    # Scale also Tk default fonts (used by menus, entries...). Depending on
    # how Tk was built, they are defined in points or in pixels (negative
    # sizes), so scale them explicitly in both cases
    if SCALINGFACTOR == 1.0:
        return
    from tkinter import font as tkfont
    for fontName in tkfont.names(root):
        thisFont = tkfont.nametofont(fontName, root=root)
        size = int(thisFont.cget('size'))
        newSize = int(round(size * SCALINGFACTOR))
        if newSize == 0:
            newSize = 1 if size > 0 else -1
        thisFont.configure(size=newSize)
