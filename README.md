# regression-ruby

Ordinary least squares multiple regression in plain Ruby, with fit statistics,
significance tests and prediction / confidence intervals.

## Install

```bash
bundle install
```

The only runtime dependency is the [`distribution`](https://rubygems.org/gems/distribution) gem
(for the t and F distributions).

## Usage

Every row of `xs` starts with `1`, the intercept column. `ys` can be a flat array
or an array of one-element rows.

```ruby
require_relative 'lib/regression'

y  = [12.4, 11.7, 12.4, 10.8,  9.4,  9.5,  8.0,  7.5]
x1 = [28.0, 28.0, 32.5, 39.0, 45.9, 57.8, 58.1, 62.5]
x2 = [  18,   14,   24,   22,    8,   16,    1,    0]
xs = y.each_index.map { |i| [1, x1[i], x2[i]] }

model = Regression.new(xs, y)

model.coefficients        # => [13.1087, -0.0900, 0.0825]
model.standard_error      # => 0.3671
model.r_squared           # => 0.9736
model.adjusted_r_squared  # => 0.9631
model.f_statistic         # => 92.30
model.t_values            # => [15.32, -6.39, 3.75]
model.significant?        # => true  (F test at 95%)
model.significant?(0.95, 1) # => true (two-sided t test on coefficient 1)

point = [1, 40, 10]
model.estimate(point)               # => 10.3331
model.prediction_interval(point)    # => [9.2928, 11.3735]  (95%, new observation)
model.confidence_interval(point)    # => [9.8949, 10.7713]  (95%, mean response)
model.quantile(point, 0.025)        # => 9.2928
model.probability_above(point, 9.293) # => 0.975
```

Bad input raises `Regression::InvalidDataError` (a subclass of `ArgumentError`):
mismatched row counts, ragged rows, a missing intercept column, non-numeric
values, collinear columns, or no more observations than coefficients.

## Tests

```bash
bundle exec rake test
```
