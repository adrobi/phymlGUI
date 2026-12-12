"""User-initiated package download. Never launch, extract or replace an existing file."""
import hashlib
import os
from pathlib import Path
import re

from PySide6.QtCore import QUrl
from PySide6.QtNetwork import QNetworkRequest, QNetworkReply

from phyml_core.i18n import _t


def package(payload):
    tag = payload.get('tag_name', '')
    if not isinstance(tag, str) or not re.fullmatch(r'v\d+\.\d+\.\d+', tag, re.ASCII):
        return None
    suffix = 'windows-x64.zip' if os.name == 'nt' else 'x86_64.AppImage'
    name = f'phymlGUI-{tag[1:]}-{suffix}'
    url = f'https://github.com/adrobi/phymlGUI/releases/download/{tag}/{name}'
    for asset in payload.get('assets') or []:
        if not isinstance(asset, dict) or asset.get('browser_download_url') != url:
            continue
        digest = str(asset.get('digest'))
        if re.fullmatch('sha256:[a-f0-9]{64}', digest):
            return name, url, digest[7:]
    return None


def store_verified(folder, name, data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(_t('digest_error'))
    dest = Path(folder) / name
    # Exclusive creation also protects a concurrently downloaded version.
    stream = dest.open('xb')
    try:
        with stream:
            stream.write(data)
        if name.endswith('.AppImage'):
            dest.chmod(0o755)
    except OSError:
        dest.unlink(missing_ok=True)
        raise
    return dest


def download(window):
    button = window.download_btn
    name, url, digest = window.update_package
    folder = Path(os.environ['APPIMAGE']).parent if os.environ.get('APPIMAGE') else Path(window.paths.app_dir)
    request = QNetworkRequest(QUrl(url))
    request.setTransferTimeout(60000)
    button.setEnabled(False)
    reply = window.network.get(request)
    def progress(done, total):
        if total > 0:
            button.setText(f'{100 * done // total}%')
        if done > 512 * 1024**2:
            reply.abort()
    def finish():
        try:
            if reply.error() != QNetworkReply.NoError:
                raise OSError(reply.errorString())
            path = store_verified(folder, name, bytes(reply.readAll()), digest)
            window.status.showMessage(_t('downloaded').format(path), 60000)
            button.hide()
        except (ValueError, OSError) as exc:
            button.setText(_t('download_update'))
            button.setEnabled(True)
            window.status.showMessage(str(exc), 30000)
        finally:
            reply.deleteLater()
    reply.downloadProgress.connect(progress)
    reply.finished.connect(finish)
