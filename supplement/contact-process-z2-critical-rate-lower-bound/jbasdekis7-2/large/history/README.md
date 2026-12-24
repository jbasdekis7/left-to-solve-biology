# Independent small check for the additional vacancy comparisons

The [proof](MEMORY.md) and [rational calculation](memory.py) give coefficients for flags 126. The [previous protocol](../expanded/README.md) describes the binary format. Flags 126 add 64 to 62 without changing any fields. The array of choices is identical in format. This directory contains the extended checker so the earlier replay can keep its original implementation.

From this directory on little-endian Linux with Python 3.10 or later, assertions enabled and a C++20 compiler, run

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra -DSORT_LIMIT=127 \
  -fsanitize=signed-integer-overflow -fno-sanitize-recover=signed-integer-overflow \
  large_audit.cpp -o checker
python3 -BS small_check.py ./checker > small.new
cmp small.log small.new
~~~

The [point-set fixture](small_check.py) computes the entire sum before sending the binary example to the independent checker. It uses the original rational inequalities directly, without affine interpolation in the direct count. It checks both acceptance and rejection. The small sort limit exercises the external merge. For large witnesses use a larger limit such as 4194304. The small test checks implementation consistency. It gives no new decimal bound by itself.
