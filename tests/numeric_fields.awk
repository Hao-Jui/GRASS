# Shared by the shell gates: prepend to an awk program. NaN is judged on the text, never by comparing values: awk may
# convert "NaN" to 0, and the macOS awk evaluates NaN <= bar as true.
function nonfinite(text) {
  return tolower(text) ~ /(^|[^a-z])(nan|inf|infinity)([^a-z]|$)/ || text ~ /[*][*]/
}

# The field as a number awk can read, or "" if it is not a finite number. Fortran drops the E of a three-digit exponent.
function finite_number(field,    number, at) {
  number = field
  if (number ~ /^[-+]?([0-9]+[.][0-9]*|[.][0-9]+)[-+][0-9][0-9][0-9]$/) {
    at = length(number) - 3
    number = substr(number, 1, at - 1) "e" substr(number, at)
  }
  if (number !~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$/) return ""
  if (number + 0 > 1.797693134862315e308 || number + 0 < -1.797693134862315e308) return ""
  return number
}
