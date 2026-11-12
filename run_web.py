"""Start the Calcium Phylogenomics web app on http://127.0.0.1:8207 (local only).

    pip install -r requirements-web.txt
    python run_web.py [--port 8207]
"""
import argparse

import uvicorn

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--port", type=int, default=8207)
    a = ap.parse_args()
    print(f"Calcium Phylogenomics web app: http://127.0.0.1:{a.port}")
    uvicorn.run("web.app:app", host="127.0.0.1", port=a.port)
