"""OS integration helpers."""

from __future__ import annotations

import platform
import subprocess
from pathlib import Path


def reveal_in_file_manager(path: Path) -> None:
    """Show a file or folder in the system file manager."""
    path = path.expanduser().resolve()
    system = platform.system()
    try:
        if system == "Darwin":
            command = ["open", "-R", str(path)]
        elif system == "Windows":
            command = ["explorer", "/select,", str(path)]
        elif path.is_file():
            command = ["xdg-open", str(path.parent)]
        else:
            command = ["xdg-open", str(path)]
        subprocess.run(command, check=False)
    except OSError:
        pass


def _cocoa():
    """(objc library, NSApp) on macOS, or None."""
    if platform.system() != "Darwin":
        return None
    import ctypes
    import ctypes.util

    try:
        objc = ctypes.cdll.LoadLibrary(ctypes.util.find_library("objc"))
        ctypes.cdll.LoadLibrary(ctypes.util.find_library("AppKit"))
    except OSError:
        return None
    objc.objc_getClass.restype = ctypes.c_void_p
    objc.sel_registerName.restype = ctypes.c_void_p
    send = objc.objc_msgSend
    send.restype = ctypes.c_void_p
    send.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    app = send(objc.objc_getClass(b"NSApplication"), objc.sel_registerName(b"sharedApplication"))
    return (objc, app) if app else None


def bring_app_to_front() -> bool:
    """macOS: make EditBrowser the active app. Started from Terminal or a .command file
    it otherwise stays in the background, and a window of an app in the background does
    not follow the mouse (menus do not open their submenus on hover until a click
    activates it). Returns whether the app is active now; elsewhere it does nothing."""
    got = _cocoa()
    if got is None:
        return False
    import ctypes

    objc, app = got
    sel = objc.sel_registerName
    send0 = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p)(
        ("objc_msgSend", objc))
    activate = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_bool)(
        ("objc_msgSend", objc))
    activate(app, sel(b"activateIgnoringOtherApps:"), True)       # before macOS 14
    responds = ctypes.CFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p,
                                ctypes.c_void_p)(("objc_msgSend", objc))
    if responds(app, sel(b"respondsToSelector:"), sel(b"activate")):
        send0(app, sel(b"activate"))                               # macOS 14 and later
    me = send0(objc.objc_getClass(b"NSRunningApplication"), sel(b"currentApplication"))
    if me:
        with_options = ctypes.CFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p,
                                        ctypes.c_ulong)(("objc_msgSend", objc))
        with_options(me, sel(b"activateWithOptions:"), 1 | 2)     # all windows, ignoring others
    is_active = ctypes.CFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p)(
        ("objc_msgSend", objc))
    return bool(is_active(app, objc.sel_registerName(b"isActive")))


def set_title_text_hidden(widget, hidden: bool) -> bool:
    """macOS: hide (or show again) the window title text, so tabs drawn up in the
    title bar are not written over. Elsewhere it does nothing."""
    # only the Cocoa platform's window id is an NSView: under the offscreen platform
    # (tests) it is a plain number, and sending it a message crashed Python
    from PySide6.QtGui import QGuiApplication

    if QGuiApplication.platformName() != "cocoa":
        return False
    got = _cocoa()
    if got is None:
        return False
    import ctypes

    objc, _app = got
    sel = objc.sel_registerName
    try:
        view = int(widget.winId())
    except (RuntimeError, TypeError, ValueError):
        return False
    if not view:
        return False
    is_kind = ctypes.CFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p,
                               ctypes.c_void_p)(("objc_msgSend", objc))
    ns_view = objc.objc_getClass(b"NSView")
    if not ns_view or not is_kind(view, sel(b"isKindOfClass:"), ns_view):
        return False
    send0 = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p)(
        ("objc_msgSend", objc))
    window = send0(view, sel(b"window"))
    if not window:
        return False
    set_long = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_long)(
        ("objc_msgSend", objc))
    set_long(window, sel(b"setTitleVisibility:"), 1 if hidden else 0)   # NSWindowTitleHidden
    return True


# the items macOS puts into any menu called Edit on its own (qian 2026-12-14: not
# wanted). Dictation and Emoji & Symbols have switches in the user defaults; AutoFill
# has none, so tidy_edit_menu takes out whatever in Edit EditBrowser did not add.
_SYSTEM_EDIT_KEYS = (b"NSDisabledDictationMenuItem", b"NSDisabledCharacterPaletteMenuItem",
                     b"NSDisabledAutoFillMenuItem")


def hide_system_edit_items() -> None:
    """macOS: ask AppKit not to add Start Dictation and Emoji & Symbols (and AutoFill,
    where that switch is read) to the Edit menu. Call before the menus are built;
    elsewhere it does nothing."""
    try:
        got = _cocoa()
        if got is None:
            return
        import ctypes

        objc, _app = got
        sel = objc.sel_registerName
        send0 = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p)(
            ("objc_msgSend", objc))
        make_str = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                                    ctypes.c_char_p)(("objc_msgSend", objc))
        set_bool = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_bool,
                                    ctypes.c_void_p)(("objc_msgSend", objc))
        defaults = send0(objc.objc_getClass(b"NSUserDefaults"), sel(b"standardUserDefaults"))
        ns_string = objc.objc_getClass(b"NSString")
        if not defaults or not ns_string:
            return
        for key in _SYSTEM_EDIT_KEYS:
            name = make_str(ns_string, sel(b"stringWithUTF8String:"), key)
            if name:
                set_bool(defaults, sel(b"setBool:forKey:"), True, name)
    except Exception:       # never stop the app over a menu nicety
        pass


def tidy_edit_menu(title: str = "Edit") -> int:
    """macOS: take out of the menu bar's Edit menu the items AppKit added there
    (AutoFill, Start Dictation, Emoji & Symbols) and the separators left over. Qt's
    own items are kept. Returns how many items were taken out; elsewhere 0."""
    from PySide6.QtGui import QGuiApplication

    if QGuiApplication.platformName() != "cocoa":
        return 0
    try:
        got = _cocoa()
        if got is None:
            return 0
        import ctypes

        objc, app = got
        sel = objc.sel_registerName
        vp, lp = ctypes.c_void_p, ctypes.c_long
        send0 = ctypes.CFUNCTYPE(vp, vp, vp)(("objc_msgSend", objc))
        count = ctypes.CFUNCTYPE(lp, vp, vp)(("objc_msgSend", objc))
        at = ctypes.CFUNCTYPE(vp, vp, vp, lp)(("objc_msgSend", objc))
        remove = ctypes.CFUNCTYPE(None, vp, vp, lp)(("objc_msgSend", objc))
        is_sep = ctypes.CFUNCTYPE(ctypes.c_bool, vp, vp)(("objc_msgSend", objc))
        utf8 = ctypes.CFUNCTYPE(ctypes.c_char_p, vp, vp)(("objc_msgSend", objc))
        objc.object_getClassName.restype = ctypes.c_char_p
        objc.object_getClassName.argtypes = [vp]

        def text(obj) -> str:
            s = send0(obj, sel(b"title")) if obj else None
            raw = utf8(s, sel(b"UTF8String")) if s else None
            return raw.decode("utf-8", "replace") if raw else ""

        main = send0(app, sel(b"mainMenu"))
        if not main:
            return 0
        menu = None
        want = title.replace("&", "").strip()
        for i in range(count(main, sel(b"numberOfItems"))):
            item = at(main, sel(b"itemAtIndex:"), i)
            if item and text(item).replace("&", "").strip() == want:
                menu = send0(item, sel(b"submenu"))
                break
        if not menu:
            return 0
        removed = 0
        # items Qt made are its own classes (QCocoaNSMenuItem…); AppKit's are not
        for i in reversed(range(count(menu, sel(b"numberOfItems")))):
            item = at(menu, sel(b"itemAtIndex:"), i)
            if not item or is_sep(item, sel(b"isSeparatorItem")):
                continue
            cls = (objc.object_getClassName(item) or b"").decode("ascii", "replace")
            if not cls.startswith("Q"):
                remove(menu, sel(b"removeItemAtIndex:"), i)
                removed += 1
        if removed:
            # separators left at the top, at the end or two in a row
            prev_sep = True
            i = 0
            while i < count(menu, sel(b"numberOfItems")):
                sep = bool(is_sep(at(menu, sel(b"itemAtIndex:"), i), sel(b"isSeparatorItem")))
                if sep and prev_sep:
                    remove(menu, sel(b"removeItemAtIndex:"), i)
                    continue
                prev_sep = sep
                i += 1
            n = count(menu, sel(b"numberOfItems"))
            while n and is_sep(at(menu, sel(b"itemAtIndex:"), n - 1), sel(b"isSeparatorItem")):
                remove(menu, sel(b"removeItemAtIndex:"), n - 1)
                n -= 1
        return removed
    except Exception:       # never stop the app over a menu nicety
        return 0
