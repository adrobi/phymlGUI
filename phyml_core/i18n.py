import json
import locale
import os

from .utils import resource_path


def detect_language():
    try:
        for var in ('LC_ALL', 'LC_MESSAGES', 'LANG', 'LANGUAGE'):
            val = os.environ.get(var, '')
            if val:
                if val.lower().startswith('ru'):
                    return 'ru'
                break
        lang, _ = locale.getlocale()
        if lang and lang.lower().startswith('ru'):
            return 'ru'
        if os.name == 'nt':
            import ctypes
            # Primary language ID 0x19 is LANG_RUSSIAN.
            if (ctypes.windll.kernel32.GetUserDefaultUILanguage() & 0x3FF) == 0x19:
                return 'ru'
    except Exception:
        pass
    return 'en'


def load_translations():
    """ Load localization strings from external JSON file """
    locales_path = resource_path('locales.json')
    if not os.path.exists(locales_path):
        # fallback: next to the package root (CLI runs from any cwd)
        locales_path = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'locales.json')
    if not os.path.exists(locales_path):
        print(f"Warning: {locales_path} not found. Fallback to empty dictionary.")
        return {"en": {}, "ru": {}}

    try:
        with open(locales_path, 'r', encoding='utf-8') as f:
            return json.load(f)
    except Exception as e:
        print(f"Error loading {locales_path}: {e}")
        return {"en": {}, "ru": {}}


LANG = detect_language()
STRINGS = load_translations()


def _t(key):
    """ Returns the translated string by key """
    return STRINGS.get(LANG, {}).get(key, key)
