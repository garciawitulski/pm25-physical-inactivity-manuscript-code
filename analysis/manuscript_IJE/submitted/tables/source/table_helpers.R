# Helper functions shared by build_table2_burden.R and build_tables.R (base R only).
#
# The last printed digit of a table entry can depend on how a number is read from text, rounded and
# written. The conversions built into R (as.numeric, sprintf) are accurate to about one unit in the
# last place of a double, which is not enough to make every digit reproducible. For example, 2.675 is
# stored as 2.67499999999999982236431605997495353221893310546875, so whether it prints as 2.67 or 2.68
# depends on the exact value being used. The functions of the first two sections therefore work on
# the exact decimal expansion of a double:
#   parse_decimal()     decimal text to the nearest double
#   format_shortest()   shortest decimal text that converts back to the same double
#   format_fixed()      fixed notation, rounded to nearest on the exact value (half to even)
#   format_sci()        scientific notation, rounded in the same way
#   round_digits()      rounding of a sequence of decimal digits
# The third section reads and writes text and CSV files:
#   read_text(), write_text(), csv_line(), read_csv_text(), read_csv_typed(), csv_number(),
#   whole_column(), csv_column()

# ----------------------------------------------------------------------------- exact decimals
# A positive double is m * 2^e with m a whole number below 2^53. Whole numbers of any size are held
# as base-10^7 limbs (least significant first), and a decimal as list(d = digits of a whole number,
# dec = number of those digits that are decimals).

POW2 <- cumprod(c(1, rep(2, 26)))             # 2^0 ... 2^26
POW5 <- cumprod(c(1, rep(5, 11)))             # 5^0 ... 5^11
POW10 <- cumprod(c(1, rep(10, 22)))           # 10^0 ... 10^22, all exact in double precision
TWO26 <- POW2[27]
TWO52 <- TWO26 * TWO26

big_muladd <- function(a, k, add = 0) {
  # a * k + add for a whole number a in limbs; k and add are whole numbers up to 2^26
  a <- a * k
  a[1] <- a[1] + add
  carry <- 0
  for (i in seq_along(a)) {
    v <- a[i] + carry
    carry <- floor(v / 1e7)
    a[i] <- v - carry * 1e7
  }
  while (carry > 0) {
    q <- floor(carry / 1e7)
    a <- c(a, carry - q * 1e7)
    carry <- q
  }
  a
}

double_parts <- function(x) {
  # m and e with x == m * 2^e for a positive double x; 2^52 <= m < 2^53 unless x is subnormal
  e <- max(floor(log2(x)) - 52, -1074)
  m <- x / 2^e
  while (m >= 2 * TWO52) { e <- e + 1; m <- m / 2 }
  while (m < TWO52 && e > -1074) { e <- e - 1; m <- m * 2 }
  list(m = m, e = e)
}

scaled_digits <- function(m, e, k = 1, add = 0) {
  # (m * k + add) * 2^e as a decimal; m is a whole number below 2^53, k and add are small
  hi <- floor(m / TWO26)
  a <- big_muladd(c(hi %% 1e7, hi %/% 1e7), TWO26, m - hi * TWO26)
  if (k != 1 || add != 0) a <- big_muladd(a, k, add)
  if (e >= 0) {
    for (i in seq_len(e %/% 26)) a <- big_muladd(a, TWO26)
    a <- big_muladd(a, POW2[e %% 26 + 1])
  } else {
    for (i in seq_len((-e) %/% 11)) a <- big_muladd(a, POW5[12])
    a <- big_muladd(a, POW5[(-e) %% 11 + 1])
  }
  txt <- paste(sprintf("%07d", as.integer(rev(a))), collapse = "")
  list(d = utf8ToInt(sub("^0+(?=[0-9])", "", txt, perl = TRUE)) - 48L, dec = max(-e, 0))
}

dec_cmp <- function(a, b) {
  # -1, 0 or 1 as the decimal a is below, equal to or above the decimal b
  dec <- max(a$dec, b$dec)
  x <- c(a$d, integer(dec - a$dec))
  y <- c(b$d, integer(dec - b$dec))
  n <- max(length(x), length(y))
  x <- c(integer(n - length(x)), x)
  y <- c(integer(n - length(y)), y)
  i <- which(x != y)[1]
  if (is.na(i)) 0L else if (x[i] > y[i]) 1L else -1L
}

rounding_interval <- function(x) {
  # Decimals that convert to the positive double x: those between lo and hi, the two limits included
  # when `closed`. `up` and `down` are the distances to the next double on each side.
  p <- double_parts(x)
  narrow <- p$m == TWO52 && p$e > -1074       # below a power of two the doubles are twice as dense
  list(x = scaled_digits(p$m, p$e - 2, 4),
       lo = scaled_digits(p$m - 1, p$e - 2, 4, if (narrow) 3 else 2),
       hi = scaled_digits(p$m, p$e - 2, 4, 2),
       closed = p$m %% 2 == 0, up = 2^p$e, down = if (narrow) 2^(p$e - 1) else 2^p$e)
}

shortest_decimal <- function(x) {
  # Shortest sequence of digits that converts back to the positive double x: list(d, exp10) with x
  # close to 0.d1d2... * 10^exp10. When several sequences have that length the closest to x is
  # taken, and the one with an even last digit when two are equally close.
  b <- rounding_interval(x)
  xd <- c(0L, b$x$d)
  n <- length(xd)
  inside <- function(d) {
    lo <- dec_cmp(list(d = d, dec = b$x$dec), b$lo)
    hi <- dec_cmp(list(d = d, dec = b$x$dec), b$hi)
    if (b$closed) lo >= 0 && hi <= 0 else lo > 0 && hi < 0
  }
  for (len in 1:17) {
    q <- min(len + 1L, n)                     # position of the last digit kept
    down <- xd
    if (q < n) down[(q + 1L):n] <- 0L
    up <- down
    i <- q
    up[i] <- up[i] + 1L
    while (up[i] == 10L) { up[i] <- 0L; i <- i - 1L; up[i] <- up[i] + 1L }
    rest <- if (q < n) xd[(q + 1L):n] else 0L
    half <- rest[1] == 5L && all(rest[-1] == 0L)
    up_first <- if (half) xd[q] %% 2L == 1L else rest[1] >= 5L
    for (d in if (up_first) list(up, down) else list(down, up)) {
      if (inside(d)) {
        nz <- which(d != 0L)
        return(list(d = d[nz[1]:nz[length(nz)]], exp10 = n - b$x$dec - nz[1] + 1L))
      }
    }
  }
  stop("no decimal of 17 digits converts back to ", x, call. = FALSE)
}

round_digits <- function(d, keep, half_even = TRUE) {
  # First `keep` digits of the digit sequence d, the rest rounded to nearest; an exact half goes to
  # the even digit (half_even) or up. The result is one digit longer when the rounding carries over.
  n <- length(d)
  if (keep >= n) return(c(d, integer(keep - n)))
  if (keep < 0) return(integer(0))
  head <- d[seq_len(keep)]
  rest <- d[(keep + 1L):n]
  half <- rest[1] == 5L && all(rest[-1] == 0L)
  up <- if (half) !half_even || (keep > 0 && head[keep] %% 2L == 1L) else rest[1] >= 5L
  if (!up) return(head)
  head <- c(0L, head)
  i <- keep + 1L
  head[i] <- head[i] + 1L
  while (head[i] == 10L) { head[i] <- 0L; i <- i - 1L; head[i] <- head[i] + 1L }
  if (head[1] == 0L) head[-1] else head
}

parse_decimal <- function(s) {
  # Decimal text ("12.5", ".8363254", "-1e-05") to the nearest double; an exact half goes to the
  # double with an even last bit
  m <- regmatches(s, regexec("^\\s*([+-]?)([0-9]*)\\.?([0-9]*)(?:[eE]([+-]?[0-9]+))?\\s*$", s, perl = TRUE))[[1]]
  if (length(m) == 0 || !nzchar(paste0(m[3], m[4]))) stop("not a decimal number: '", s, "'", call. = FALSE)
  sign <- if (m[2] == "-") -1 else 1
  digits <- sub("^0+", "", paste0(m[3], m[4]))
  e10 <- (if (nzchar(m[5])) as.numeric(m[5]) else 0) - nchar(m[4])
  if (!nzchar(digits)) return(sign * 0)
  y <- as.numeric(paste0(digits, "e", format(e10, scientific = FALSE)))   # first guess, a few units off at most
  if (!is.finite(y)) return(sign * y)
  target <- list(d = c(utf8ToInt(digits) - 48L, integer(max(e10, 0))), dec = max(-e10, 0))
  while (y > 0) {
    b <- rounding_interval(y)
    lo <- dec_cmp(target, b$lo)
    hi <- dec_cmp(target, b$hi)
    if (hi > 0 || (hi == 0 && !b$closed)) y <- y + b$up
    else if (lo < 0 || (lo == 0 && !b$closed)) y <- y - b$down
    else break
  }
  sign * y
}

# ----------------------------------------------------------------------------- number formats
is_negative <- function(v) v < 0 || (v == 0 && 1 / v < 0)

need_numeric <- function(x, what) {
  # Stops when x is not numeric (for example a CSV column read as text because of a stray entry)
  if (!is.numeric(x)) stop(what, "(): not a number: '", paste(utils::head(x, 1)), "'", call. = FALSE)
}

special_text <- function(v) if (is.na(v)) "nan" else if (v > 0) "inf" else "-inf"

exact_digits <- function(v) {
  # |v| as a decimal, for a finite double v
  if (v == 0) return(list(d = 0L, dec = 0))
  p <- double_parts(abs(v))
  scaled_digits(p$m, p$e)
}

group_thousands <- function(s, mark) {
  # Digits s in groups of three separated by `mark`
  n <- nchar(s)
  if (n <= 3) return(s)
  first <- (n - 1) %% 3 + 1
  paste(c(substr(s, 1, first), substring(s, seq(first + 1, n, by = 3), seq(first + 3, n, by = 3))),
        collapse = mark)
}

format_shortest <- function(x) {
  # Shortest decimal text that converts back to each double: fixed notation for exponents from -4
  # to 15 ("0.0001", "1805813.0906159282", "1000000000000000.0"), otherwise scientific ("1e-05")
  need_numeric(x, "format_shortest")
  vapply(x, function(v) {
    if (!is.finite(v)) return(special_text(v))
    if (v == 0) return(if (is_negative(v)) "-0.0" else "0.0")
    s <- shortest_decimal(abs(v))
    d <- paste(s$d, collapse = "")
    n <- nchar(d)
    p <- s$exp10
    body <- if (p > 16 || p < -3) {
      paste0(substr(d, 1, 1), if (n > 1) ".", substr(d, 2, n), "e", if (p < 1) "-" else "+",
             sprintf("%02d", abs(p - 1L)))
    } else if (p <= 0) {
      paste0("0.", strrep("0", -p), d)
    } else if (p >= n) {
      paste0(d, strrep("0", p - n), ".0")
    } else {
      paste0(substr(d, 1, p), ".", substr(d, p + 1, n))
    }
    paste0(if (v < 0) "-", body)
  }, "", USE.NAMES = FALSE)
}

format_fixed <- function(x, k, big.mark = "") {
  # Each double with k decimals, rounded to nearest on its exact value (an exact half to the even
  # digit); big.mark separates the thousands of the integer part
  need_numeric(x, "format_fixed")
  vapply(x, function(v) {
    if (!is.finite(v)) return(special_text(v))
    a <- exact_digits(v)
    d <- round_digits(a$d, length(a$d) - a$dec + k)
    d <- c(integer(max(k + 1 - length(d), 0)), d)
    whole <- paste(d[seq_len(length(d) - k)], collapse = "")
    if (nzchar(big.mark)) whole <- group_thousands(whole, big.mark)
    paste0(if (is_negative(v)) "-", whole, if (k > 0) ".", paste(d[length(d) - k + seq_len(k)], collapse = ""))
  }, "", USE.NAMES = FALSE)
}

format_sci <- function(x, k) {
  # Each double in scientific notation with k decimals ("1.29e-16"), rounded as in format_fixed
  need_numeric(x, "format_sci")
  vapply(x, function(v) {
    if (!is.finite(v)) return(special_text(v))
    a <- exact_digits(v)
    d <- round_digits(a$d, k + 1)
    e10 <- if (v == 0) 0 else length(a$d) - a$dec - 1 + (length(d) > k + 1)
    paste0(if (is_negative(v)) "-", d[1], if (k > 0) ".", paste(d[1 + seq_len(k)], collapse = ""),
           "e", if (e10 < 0) "-" else "+", sprintf("%02d", abs(e10)))
  }, "", USE.NAMES = FALSE)
}

value_text <- function(v) {
  # Text of a value in the CSV outputs: whole numbers as they are, doubles in the shortest form
  if (is.character(v)) v else if (is.integer(v)) as.character(v) else format_shortest(v)
}

# ----------------------------------------------------------------------------- text and CSV files
EOL <- if (.Platform$OS.type == "windows") "\r\n" else "\n"   # line ending of the platform

read_text <- function(path, latin1 = FALSE) {
  # Whole file as one UTF-8 string with "\n" line ends. latin1 = TRUE reads every byte as one
  # Latin-1 character; otherwise the file has to be UTF-8.
  bytes <- readBin(path, "raw", n = file.size(path))
  if (latin1) {
    txt <- intToUtf8(as.integer(bytes))
  } else {
    txt <- rawToChar(bytes)
    Encoding(txt) <- "UTF-8"
    if (!validUTF8(txt)) stop("File is not valid UTF-8: ", path, call. = FALSE)
  }
  gsub("\r\n?", "\n", txt, perl = TRUE)
}

write_text <- function(text, path, eol = EOL) {
  # One string with "\n" line breaks, written as UTF-8 (no byte-order mark) with line ending `eol`
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeBin(charToRaw(enc2utf8(gsub("\n", eol, text, fixed = TRUE))), con)
}

csv_line <- function(cells, quote_all = FALSE) {
  # One CSV line; a cell is quoted when it holds a comma, a quote or a line break, or always
  q <- quote_all | grepl("[,\"\r\n]", cells)
  cells[q] <- paste0("\"", gsub("\"", "\"\"", cells[q], fixed = TRUE), "\"")
  paste(cells, collapse = ",")
}

# Cells read as missing values in the CSV inputs
CSV_NA <- c("", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN",
            "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null")

read_csv_text <- function(path) {
  # CSV file (UTF-8) as a data frame of text columns, every cell as written in the file
  if (!file.exists(path)) stop("Input file not found: ", path, call. = FALSE)
  # A row with more fields than the header (and the first row) would be split silently into two rows
  n <- utils::count.fields(path, sep = ",", quote = "\"", comment.char = "", blank.lines.skip = TRUE)
  n <- n[!is.na(n)]   # a record over several lines is counted (in full) on its last line
  if (length(n) > 1 && any(n[-1] > max(n[1:2]))) {
    stop("A row of ", path, " has more fields than the header", call. = FALSE)
  }
  utils::read.csv(path, colClasses = "character", na.strings = character(0), check.names = FALSE,
                  encoding = "UTF-8", comment.char = "")
}

read_csv_typed <- function(path) {
  # CSV file as a data frame with typed columns (see csv_column)
  data <- read_csv_text(path)
  data[] <- lapply(data, csv_column)
  data
}

csv_number <- function(x, na_strings = CSV_NA) {
  # Numbers of a CSV column given as text. The conversion is the one under which the tables of the
  # manuscript were computed: the first 17 digits of the text, leading zeros included, are
  # accumulated in double precision and the result is scaled once by a power of ten; any further
  # digit is ignored. For numbers written with 16 or more digits the result can differ from the
  # nearest double in its last bit. Missing-value strings and text that is not a number give NA.
  x[x %in% na_strings] <- NA
  one <- function(s) {
    m <- regmatches(s, regexec("^\\s*([+-]?)([0-9]*)(?:\\.([0-9]*))?(?:[eE]([+-]?)([0-9]+))?\\s*$", s, perl = TRUE))[[1]]
    if (length(m) == 0 || !nzchar(paste0(m[3], m[4]))) {
      word <- sub("^\\+", "", toupper(trimws(s)))
      return(if (word %in% c("INF", "INFINITY")) Inf else if (word %in% c("-INF", "-INFINITY")) -Inf else NA_real_)
    }
    whole <- utf8ToInt(m[3]) - 48L
    frac <- utf8ToInt(m[4]) - 48L
    n_whole <- min(length(whole), 17L)
    n_frac <- min(length(frac), 17L - n_whole)
    number <- 0
    for (digit in c(whole[seq_len(n_whole)], frac[seq_len(n_frac)])) number <- number * 10 + digit
    if (m[2] == "-") number <- -number
    e10 <- length(whole) - n_whole - n_frac
    if (nzchar(m[6])) e10 <- e10 + (if (m[5] == "-") -1 else 1) * as.numeric(m[6])
    pow10 <- function(k) if (k <= 22) POW10[k + 1] else parse_decimal(paste0("1e", k))
    if (e10 > 308) return(if (number == 0) 0 else number * Inf)
    if (e10 > 0) return(number * pow10(e10))
    if (e10 >= -308) return(number / pow10(-e10))
    if (e10 >= -616) return(number / pow10(-308 - e10) / pow10(308))
    0
  }
  out <- rep(NA_real_, length(x))
  for (i in which(!is.na(x))) out[i] <- one(x[i])
  out
}

whole_column <- function(x, na_strings = CSV_NA) {
  # TRUE when a CSV column given as text is a column of whole numbers: no missing value, every cell
  # an optionally signed sequence of digits (spaces around it allowed), magnitudes below 2^63.
  # Such columns hold integers, and values computed from them by sums are written without decimals.
  x[x %in% na_strings] <- NA
  if (!length(x) || anyNA(x) || !all(grepl("^[ \t\n\v\f\r]*[+-]?[0-9]+[ \t\n\v\f\r]*$", x))) return(FALSE)
  all(abs(csv_number(x, character(0))) < 2^63)
}

csv_column <- function(x, na_strings = CSV_NA) {
  # A CSV column given as text, with its type: whole numbers (whole_column) become integer when they
  # fit, other numbers double (csv_number), anything else stays text; missing-value strings become NA
  x[x %in% na_strings] <- NA
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  if (whole_column(x, character(0))) {
    v <- csv_number(x, character(0))
    if (all(abs(v) <= .Machine$integer.max)) return(as.integer(v))
  }
  v <- csv_number(x, character(0))
  if (anyNA(v[!is.na(x)])) x else v
}
