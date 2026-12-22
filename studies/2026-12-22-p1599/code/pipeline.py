from associate import *


def run(k):
    path = O / ("search" + k + ".json")
    while not path.is_file():
        time.sleep(4)
    if not (O / ("phot" + k + ".json")).exists():
        review(k)
    qualify(k)


if __name__ == "__main__":
    for k in cmd:
        run(k)
