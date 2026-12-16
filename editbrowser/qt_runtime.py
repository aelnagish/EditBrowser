"""Qt environment setup: call before ``QApplication`` exists.

Keeps harmless Qt and macOS messages out of the terminal and names the app in the macOS
menu bar. Set EDITBROWSER_QUIET_QT=0 to see the messages when debugging."""

from __future__ import annotations

import os
import sys
import threading
from ctypes import c_char_p, c_void_p, cdll

APP_DISPLAY_NAME = "EditBrowser"

_MACOS_STDERR_SKIP = (
    b"IMKCFRunLoopWakeUpReliable",
    b"IMKClient subclass",
    b"IMKInputSession subclass",
    b"error messaging the mach port",
    b"TSMSendMessageToUIServer",
    # Qt, when a menu or dialog opens over the native GPU read window: harmless
    b"must be a top level window.",
)


def configure_qt_runtime() -> None:
    apply_macos_app_name()
    if (os.environ.get("EDITBROWSER_QUIET_QT") or os.environ.get("GENOMEFLOW_QUIET_QT", "1")).lower() in {"0", "false", "no"}:
        return
    _configure_qt_logging()
    _configure_macos_pointer()


def apply_macos_app_name() -> None:
    """Best-effort rename of the macOS application menu for interpreter launches."""
    if sys.platform != "darwin":
        return
    try:
        libc = cdll.LoadLibrary("/usr/lib/libc.dylib")
        if hasattr(libc, "setprogname"):
            libc.setprogname(c_char_p(APP_DISPLAY_NAME.encode("utf-8")))
    except Exception:
        pass
    try:
        import Foundation  # type: ignore[import-not-found]

        Foundation.NSProcessInfo.processInfo().setProcessName_(APP_DISPLAY_NAME)
    except Exception:
        pass
    try:
        objc = cdll.LoadLibrary("/usr/lib/libobjc.A.dylib")
        objc.objc_getClass.restype = c_void_p
        objc.sel_registerName.restype = c_void_p
        objc.objc_msgSend.restype = c_void_p

        ns_process_info = objc.objc_getClass(b"NSProcessInfo")
        ns_string = objc.objc_getClass(b"NSString")
        process_info = objc.objc_msgSend(
            c_void_p(ns_process_info),
            c_void_p(objc.sel_registerName(b"processInfo")),
        )
        app_name = objc.objc_msgSend(
            c_void_p(ns_string),
            c_void_p(objc.sel_registerName(b"stringWithUTF8String:")),
            c_char_p(APP_DISPLAY_NAME.encode("utf-8")),
        )
        objc.objc_msgSend(
            c_void_p(process_info),
            c_void_p(objc.sel_registerName(b"setProcessName:")),
            c_void_p(app_name),
        )
    except Exception:
        pass

    # The bold application-menu title on macOS comes from CFBundleName, not the
    # process name. For an interpreter launch (no .app bundle) it defaults to
    # "python3.x"; override the main bundle's info dictionary so it reads as the
    # app name instead. Must run before the Cocoa menu bar is built.
    _set_macos_bundle_name()


def _set_macos_bundle_name() -> None:
    """Rewrite CFBundleName in the running process's main bundle (best effort)."""
    if sys.platform != "darwin":
        return
    try:
        objc = cdll.LoadLibrary("/usr/lib/libobjc.A.dylib")
        objc.objc_getClass.restype = c_void_p
        objc.objc_getClass.argtypes = [c_char_p]
        objc.sel_registerName.restype = c_void_p
        objc.sel_registerName.argtypes = [c_char_p]
        objc.objc_msgSend.restype = c_void_p

        def msg(receiver, selector, *args, argtypes=()):
            objc.objc_msgSend.argtypes = [c_void_p, c_void_p, *argtypes]
            return objc.objc_msgSend(
                c_void_p(receiver),
                c_void_p(objc.sel_registerName(selector)),
                *args,
            )

        ns_bundle = objc.objc_getClass(b"NSBundle")
        ns_string = objc.objc_getClass(b"NSString")
        if not ns_bundle or not ns_string:
            return
        main_bundle = msg(ns_bundle, b"mainBundle")
        if not main_bundle:
            return
        info = msg(main_bundle, b"infoDictionary")
        if not info:
            return

        def ns_str(text: str):
            return msg(
                ns_string,
                b"stringWithUTF8String:",
                c_char_p(text.encode("utf-8")),
                argtypes=(c_char_p,),
            )

        value = ns_str(APP_DISPLAY_NAME)
        key = ns_str("CFBundleName")
        if value and key:
            msg(
                info,
                b"setObject:forKey:",
                c_void_p(value),
                c_void_p(key),
                argtypes=(c_void_p, c_void_p),
            )
    except Exception:
        pass


def _configure_qt_logging() -> None:
    rules = os.environ.get("QT_LOGGING_RULES", "").strip()
    # qt.accessibility.table: harmless "Cell requested for row N is out of
    # bounds" lines when a macOS accessibility client (VoiceOver, Hammerspoon,
    # DockDoor, ...) reads the file list while it is being refilled.
    for rule in ("qt.pointer.dispatch=false", "qt.accessibility.table=false"):
        if rule.split("=")[0] not in rules:
            rules = f"{rules};{rule}" if rules else rule
    os.environ["QT_LOGGING_RULES"] = rules


def _configure_macos_pointer() -> None:
    if sys.platform == "darwin":
        os.environ.setdefault("QT_MAC_DISABLE_TOUCH_SYNTHESIS", "1")


def install_macos_stderr_fd_filter() -> None:
    """
    Filter harmless macOS Input Method Kit (IMK) stderr noise.

    Those messages are written by Apple frameworks directly to file descriptor 2,
    so wrapping sys.stderr alone is not enough.
    """
    if sys.platform != "darwin":
        return
    if (os.environ.get("EDITBROWSER_QUIET_QT") or os.environ.get("GENOMEFLOW_QUIET_QT", "1")).lower() in {"0", "false", "no"}:
        return
    if getattr(install_macos_stderr_fd_filter, "_installed", False):
        return

    def _should_drop(line: bytes) -> bool:
        return any(fragment in line for fragment in _MACOS_STDERR_SKIP)

    def _drain_stderr(read_fd: int, saved_stderr_fd: int) -> None:
        buffer = b""
        while True:
            chunk = os.read(read_fd, 4096)
            if not chunk:
                break
            buffer += chunk
            while b"\n" in buffer:
                line, buffer = buffer.split(b"\n", 1)
                payload = line + b"\n"
                if not _should_drop(payload):
                    os.write(saved_stderr_fd, payload)
        if buffer and not _should_drop(buffer):
            os.write(saved_stderr_fd, buffer)

    try:
        read_fd, write_fd = os.pipe()
        saved_stderr_fd = os.dup(2)
        os.dup2(write_fd, 2)
        os.close(write_fd)
        thread = threading.Thread(
            target=_drain_stderr,
            args=(read_fd, saved_stderr_fd),
            name="editbrowser-stderr-filter",
            daemon=True,
        )
        thread.start()
        install_macos_stderr_fd_filter._installed = True
    except OSError:
        pass
