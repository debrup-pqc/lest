# CodedBKW.b: b_max = 3 * ceil(log(params.q, 2)). For q very close to a power of two Sage cannot
# decide the ceiling within 256 bits and raises ValueError (cf. #57, SEAL22_32768).
from sage.all import ceil, log
for k, c in ((383, 2**33 - 1), (64, 1), (383, 0)):
    q = 2**k - c
    try:
        print(k, c, ceil(log(q, 2)))
    except ValueError as e:
        print(k, c, "ValueError:", str(e)[:70], "...")
print("q.bit_length() gives the same ceiling exactly:", (2**383 - 2**33 + 1).bit_length())
