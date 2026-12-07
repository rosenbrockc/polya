#!/bin/bash
# Checks polya() on counts too large for 64-bit integers, and checks that it stops with an
# error (rather than returning a wrong number) when the count overflows integer(lint) or the
# operations are not a group. Build first with: make F90=gfortran test_large_counts.x
#
# The cyclic group C_n on n positions with color counts c_1, ..., c_k has the closed-form count
#   (1/n) * sum over d dividing gcd(n, c_1, ..., c_k) of phi(d) * (n/d)! / ((c_1/d)! ... (c_k/d)!)
# The expected values below come from this formula, evaluated with exact integers.
X=./test_large_counts.x
pass=0; fail=0

expect() {  # expect VALUE ARGS...
  want=$1; shift
  got=$($X "$@" 2>&1)
  if [ "$got" = "$want" ]; then pass=$((pass+1)); else fail=$((fail+1)); echo "FAIL $*: got $got, want $want"; fi
}
expect_stop() {  # expect_stop ARGS...
  out=$($X "$@" 2>&1)
  if [ $? -ne 0 ] && echo "$out" | grep -q "Error"; then pass=$((pass+1)); else fail=$((fail+1)); echo "FAIL $*: expected an error stop, got $out"; fi
}

expect 10 4 4
expect 3446167860 20 20
expect 7506908923471954 31 31
expect 28634752211620266 32 32
expect 1343840109168425292660 40 40
expect 185033251616 10 10 10
expect 9630520241308022913838496 20 20 20
# A count of about 6.7 x 10^38, too large for a 128-bit integer.
expect_stop 70 70
# Rotations of 8 positions without the identity: the sum is 10, which 7 does not divide.
expect_stop 4 4 noidentity

echo "pass=$pass fail=$fail"
[ $fail -eq 0 ]
