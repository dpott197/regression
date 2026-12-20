require 'matrix'
require 'distribution'

# Ordinary least squares multiple regression.
#
#   xs = [[1, 28.0, 18], [1, 28.0, 14], ...]   # each row starts with 1 (intercept)
#   ys = [12.4, 11.7, ...]                     # or [[12.4], [11.7], ...]
#   model = Regression.new(xs, ys)
#   model.coefficients          # => [b0, b1, b2]
#   model.estimate([1, 40, 10]) # => point prediction
#
# Every statistic is computed once in the constructor, so the object is
# immutable and nothing depends on the order in which methods are called.
class Regression
  # Raised when the data cannot be fitted: mismatched sizes, a missing
  # intercept column, collinear columns or too few observations.
  class InvalidDataError < ArgumentError; end

  attr_reader :n, :k,
              :coefficients,
              :degrees_of_freedom,
              :y_average,
              :y_estimates,
              :errors,
              :total_variation,
              :explained_variation,
              :unexplained_variation,
              :standard_error,
              :r_squared,
              :adjusted_r_squared,
              :r,
              :t_values

  # xs: array of rows; the first value of every row must be 1 (the intercept).
  # ys: array of numbers, or array of one-element rows.
  def initialize(xs, ys)
    ys = ys.flatten
    validate!(xs, ys)

    x = Matrix.rows(xs)
    @n = x.row_size
    @k = x.column_size - 1
    @degrees_of_freedom = n - (k + 1)

    xtx = x.transpose * x
    raise InvalidDataError, 'columns of x are linearly dependent' unless xtx.regular?

    @xtx_inverse = xtx.inverse
    @coefficient_vector = @xtx_inverse * x.transpose * Matrix.column_vector(ys)
    @coefficients = @coefficient_vector.column(0).to_a.map(&:to_f)

    @y_estimates = xs.map { |row| estimate(row) }
    @errors = ys.each_with_index.map { |y, i| y.to_f - @y_estimates[i] }
    @y_average = ys.sum.to_f / n

    @total_variation = ys.sum { |y| (y - y_average)**2 }
    @explained_variation = @y_estimates.sum { |y_hat| (y_hat - y_average)**2 }
    @unexplained_variation = @errors.sum { |e| e**2 }

    @standard_error = Math.sqrt(unexplained_variation / degrees_of_freedom)
    @r_squared = explained_variation / total_variation
    @adjusted_r_squared = 1.0 - (1.0 - r_squared) * (n - 1.0) / degrees_of_freedom
    @r = Math.sqrt(r_squared)
    @t_values = coefficients.each_index.map do |i|
      coefficients[i] / (standard_error * Math.sqrt(@xtx_inverse[i, i].to_f))
    end
  end

  # Sum of squared residuals (the same quantity as unexplained_variation).
  def sum_of_squared_errors
    unexplained_variation
  end

  # Overall F statistic. Undefined (nil) for an intercept-only model.
  def f_statistic
    return nil if k.zero?

    (explained_variation / k) / (unexplained_variation / degrees_of_freedom)
  end

  # Point prediction for one row (array or 1-row Matrix, intercept included).
  def estimate(x)
    row = to_row(x)
    (row * @coefficient_vector)[0, 0].to_f
  end

  # x'(X'X)^-1 x for one row: how far x sits from the centre of the data.
  def distance_value(x)
    row = to_row(x)
    (row * @xtx_inverse * row.transpose)[0, 0].to_f
  end

  # The value below which y falls with the given probability.
  #
  # With mean: false (the default) this is for a single new observation at x
  # (prediction interval); with mean: true it is for the mean of y at x
  # (confidence interval).
  #
  #   quantile(x, 0.025) # lower end of a 95% prediction interval
  #   quantile(x, 0.975) # upper end
  def quantile(x, probability, mean: false)
    check_probability!(probability)
    estimate(x) + Distribution::T.p_value(probability, degrees_of_freedom) * interval_standard_error(x, mean)
  end

  # [lower, upper] bounds containing y with the given confidence.
  def prediction_interval(x, confidence = 0.95)
    two_sided(x, confidence, false)
  end

  # [lower, upper] bounds containing the mean of y at x with the given confidence.
  def confidence_interval(x, confidence = 0.95)
    two_sided(x, confidence, true)
  end

  # P(y_new < y) for a new observation at x.
  def probability_below(x, y, mean: false)
    t = (y - estimate(x)) / interval_standard_error(x, mean)
    Distribution::T.cdf(t, degrees_of_freedom)
  end

  # P(y_new > y) for a new observation at x.
  def probability_above(x, y, mean: false)
    1.0 - probability_below(x, y, mean: mean)
  end

  # With no column: is the model as a whole significant (F test)?
  # With a column index: is that coefficient non-zero (two-sided t test)?
  def significant?(confidence = 0.95, column = nil)
    check_probability!(confidence)
    if column.nil?
      return false if k.zero?

      Distribution::F.cdf(f_statistic, k, degrees_of_freedom) > confidence
    else
      t = t_values.fetch(column)
      p_value = 2.0 * (1.0 - Distribution::T.cdf(t.abs, degrees_of_freedom))
      p_value < 1.0 - confidence
    end
  end

  private

  def validate!(xs, ys)
    raise InvalidDataError, 'xs must be a non-empty array of rows' unless xs.is_a?(Array) && !xs.empty?
    raise InvalidDataError, "xs has #{xs.size} rows but ys has #{ys.size} values" unless xs.size == ys.size
    raise InvalidDataError, 'every row of xs must be an array' unless xs.all? { |row| row.is_a?(Array) }
    raise InvalidDataError, 'every row of xs must have the same length' unless xs.map(&:size).uniq.size == 1
    raise InvalidDataError, 'every row of xs must start with 1 (the intercept column)' unless xs.all? { |row| row.first == 1 }
    raise InvalidDataError, 'xs and ys must contain only numbers' unless (xs.flatten + ys).all? { |v| v.is_a?(Numeric) }
    raise InvalidDataError, 'need more observations than coefficients' unless xs.size > xs.first.size
  end

  def to_row(x)
    values = x.to_a.flatten
    unless values.size == k + 1
      raise ArgumentError, "expected #{k + 1} values (intercept included), got #{values.size}"
    end

    Matrix.row_vector(values)
  end

  def interval_standard_error(x, mean)
    penalty = mean ? 0.0 : 1.0
    standard_error * Math.sqrt(penalty + distance_value(x))
  end

  def two_sided(x, confidence, mean)
    check_probability!(confidence)
    tail = (1.0 - confidence) / 2.0
    [quantile(x, tail, mean: mean), quantile(x, 1.0 - tail, mean: mean)]
  end

  def check_probability!(p)
    raise ArgumentError, 'probability must be between 0 and 1' unless p.is_a?(Numeric) && p > 0 && p < 1
  end
end
