import json
import os
import urllib.request

BASE_DIR = str(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data"))
EMP_URL = "https://api.osf.io/v2/nodes/zcytb/files/osfstorage/68b12fee8fdb03009a780af0/"
SIM_URL = "https://api.osf.io/v2/nodes/zcytb/files/osfstorage/68acdd564cf6df5dadbcbcf9/"


def fetch_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))


def sync_folder(api_url, local_dir, download_files=True, max_mb=100):
    os.makedirs(local_dir, exist_ok=True)
    url = api_url
    while url:
        data = fetch_json(url)
        for item in data.get("data", []):
            attr = item["attributes"]
            kind = attr["kind"]
            name = attr["name"]
            if kind == "folder":
                sub_url = item["relationships"]["files"]["links"]["related"]["href"]
                print(f"[DIR]  {os.path.join(local_dir, name)}")
                sync_folder(sub_url, os.path.join(local_dir, name), download_files, max_mb)
            else:
                size = attr.get("size") or 0
                dl_url = item["links"]["download"]
                dest = os.path.join(local_dir, name)
                size_mb = size / (1024 * 1024)
                print(f"[FILE] {dest} ({size_mb:.2f} MB)")
                if download_files and size_mb <= max_mb:
                    req = urllib.request.Request(dl_url, headers={"User-Agent": "Mozilla/5.0"})
                    with urllib.request.urlopen(req, timeout=60) as resp, open(dest, "wb") as out:
                        out.write(resp.read())
        url = data.get("links", {}).get("next")


if __name__ == "__main__":
    print("=== Downloading Empirical Validation ===")
    sync_folder(EMP_URL, os.path.join(BASE_DIR, "empirical"), download_files=True, max_mb=100)
    print("\n=== Listing Simulation Folder Manifest ===")
    sync_folder(SIM_URL, os.path.join(BASE_DIR, "simulation_manifest"), download_files=False)
