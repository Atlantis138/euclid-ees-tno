from start import *

for k, t, x, y in [
    ("p5", 2460309.56421, 12.832269, 5.751504),
    ("h451", 2458779.80726, 7.90129, 0.786694),
]:
    q = {
        "-ep": t,
        "-ra": x,
        "-dec": y,
        "-rd": 0.4,
        "-loc": "W84" if k == "p5" else "T09",
        "-mime": "text",
        "-output": "all",
    }
    for j in range(3):
        import time

        try:
            r = requests.get(
                "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
                params=q,
                timeout=45,
            )
            print(k, r.status_code, r.text[:180], flush=True)
            if r.status_code == 200 and len(r.content) > 100:
                open("results/" + k + ".sky", "wb").write(r.content)
                break
        except Exception as e:
            print(type(e))
        time.sleep(3**j)
