import requests

with open("data (1).txt") as f:
    urls = [line.strip() for line in f if line.strip()]

for url in urls:
    filename = url.split("/")[-1]
    print(f"Downloading {filename}...")

    r = requests.get(url, stream=True)
    r.raise_for_status()

    with open(filename, "wb") as out:
        for chunk in r.iter_content(chunk_size=8192):
            out.write(chunk)