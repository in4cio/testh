"""Feeds a queue from a stream, one value at a time, until it first exceeds a
level. Prints the same as stream.c."""
import testh

s, q, slots = testh.Stream("msc", h=0.84, seed=42), 0.0, 0
while q <= 160:
    q = max(0.0, q + next(s) - 0.94)
    slots += 1
print(f"The queue first exceeds 160 after {slots} slots")
