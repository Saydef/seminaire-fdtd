import numpy as np

def relative_error(value, reference):
    reference = np.asarray(reference)
    value = np.asarray(value)
    return np.linalg.norm(value-reference) / np.linalg.norm(reference)

def db20(x, floor=1e-15):
    x = np.maximum(np.abs(x), floor)
    return 20*np.log10(x)


def controle(nom, valeur, attendu, tol=0.02):
    """Affiche OK ou À REVOIR sans donner la valeur attendue."""
    try:
        ok = bool(np.all(np.abs(np.asarray(valeur, float) - attendu) <= tol*max(1e-300, np.max(np.abs(attendu)))))
    except (TypeError, ValueError):
        ok = False
    print(f"{'OK       ' if ok else 'À REVOIR '} {nom}")
    return ok
