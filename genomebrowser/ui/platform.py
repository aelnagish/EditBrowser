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
    """macOS: make GenomeBrowser the active app. Started from Terminal or a .command file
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
