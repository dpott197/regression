require 'minitest/autorun'
require_relative '../lib/regression'

# Reference data: fuel consumption (y) against average temperature (x1) and
# chill index (x2). Expected values match the published textbook solution:
# b = (13.1087, -0.0900, 0.0825), s = 0.3671, R^2 = 0.974.
class RegressionTest < Minitest::Test
  Y  = [12.4, 11.7, 12.4, 10.8,  9.4,  9.5,  8.0,  7.5].freeze
  X1 = [28.0, 28.0, 32.5, 39.0, 45.9, 57.8, 58.1, 62.5].freeze
  X2 = [18,   14,   24,   22,    8,   16,    1,    0].freeze
  XS = Y.each_index.map { |i| [1, X1[i], X2[i]] }.freeze
  POINT = [1, 40, 10].freeze
  DELTA = 1e-9

  def setup
    @model = Regression.new(XS, Y)
  end

  def test_coefficients
    expected = [13.108737219441378, -0.09001387175448125, 0.08249497405529857]
    expected.zip(@model.coefficients).each { |e, a| assert_in_delta e, a, DELTA }
  end

  def test_sizes_and_degrees_of_freedom
    assert_equal 8, @model.n
    assert_equal 2, @model.k
    assert_equal 5, @model.degrees_of_freedom
  end

  def test_fit_statistics
    assert_in_delta 0.367078199836813, @model.standard_error, DELTA
    assert_in_delta 0.9736295504094289, @model.r_squared, DELTA
    assert_in_delta 0.9630813705732004, @model.adjusted_r_squared, DELTA
    assert_in_delta Math.sqrt(0.9736295504094289), @model.r, DELTA
    assert_in_delta 92.30308598506512, @model.f_statistic, 1e-7
    assert_in_delta 0.673732023977176, @model.sum_of_squared_errors, DELTA
    assert_in_delta 25.54875, @model.total_variation, DELTA
    assert_in_delta @model.total_variation,
                    @model.explained_variation + @model.unexplained_variation, 1e-9
  end

  def test_t_values
    expected = [15.319349141575282, -6.394229352088721, 3.7493373356985114]
    expected.zip(@model.t_values).each { |e, a| assert_in_delta e, a, 1e-7 }
  end

  def test_residuals_sum_to_zero
    assert_in_delta 0.0, @model.errors.sum, 1e-9
    assert_equal Y.size, @model.y_estimates.size
  end

  def test_estimate_accepts_array_or_matrix
    assert_in_delta 10.333132089815114, @model.estimate(POINT), DELTA
    assert_in_delta 10.333132089815114, @model.estimate(Matrix[POINT]), DELTA
  end

  def test_distance_value
    assert_in_delta 0.2156687027981243, @model.distance_value(POINT), DELTA
  end

  def test_prediction_interval
    lower, upper = @model.prediction_interval(POINT)
    assert_in_delta 9.29276762699449, lower, 1e-7
    assert_in_delta 11.37349655263574, upper, 1e-7
    assert_in_delta lower, @model.quantile(POINT, 0.025), DELTA
    assert_in_delta upper, @model.quantile(POINT, 0.975), DELTA
  end

  def test_confidence_interval_is_narrower_than_prediction_interval
    c_low, c_high = @model.confidence_interval(POINT)
    p_low, p_high = @model.prediction_interval(POINT)
    assert c_low > p_low
    assert c_high < p_high
    assert_in_delta @model.estimate(POINT), (c_low + c_high) / 2, 1e-9
  end

  def test_probabilities
    estimate = @model.estimate(POINT)
    assert_in_delta 0.5, @model.probability_above(POINT, estimate), DELTA
    assert_in_delta 0.975, @model.probability_above(POINT, 9.29276762699449), 1e-5
    assert_in_delta 0.025, @model.probability_below(POINT, 9.29276762699449), 1e-5
    assert_in_delta 1.0, @model.probability_above(POINT, 10.0) + @model.probability_below(POINT, 10.0), DELTA
  end

  def test_significance_uses_two_sided_t_test
    assert @model.significant?
    assert @model.significant?(0.95, 1), 'a strongly negative coefficient must count as significant'
    assert @model.significant?(0.95, 2)
  end

  def test_insignificant_coefficient
    noise = [[1, 1], [1, 2], [1, 3], [1, 4], [1, 5], [1, 6]]
    model = Regression.new(noise, [5, 3, 6, 2, 6, 4])
    refute model.significant?(0.95, 1)
    refute model.significant?
  end

  def test_accepts_nested_ys_and_integer_data
    model = Regression.new([[1, 1], [1, 2], [1, 3], [1, 4]], [[2], [4], [6], [8.5]])
    assert_in_delta 2.15, model.coefficients[1], 1e-9
    assert_kind_of Float, model.coefficients[0]
  end

  def test_order_of_calls_does_not_matter
    fresh = Regression.new(XS, Y)
    assert_in_delta @model.unexplained_variation, fresh.errors.sum { |e| e**2 }, 1e-12
  end

  def test_no_public_setters
    refute_respond_to @model, :coefficients=
    refute_respond_to @model, :standard_error=
  end

  def test_mismatched_row_counts_raise
    error = assert_raises(Regression::InvalidDataError) { Regression.new([[1, 1], [1, 2]], [1]) }
    assert_match(/2 rows but ys has 1/, error.message)
  end

  def test_ragged_rows_raise
    assert_raises(Regression::InvalidDataError) { Regression.new([[1, 1], [1, 2, 3], [1, 4]], [1, 2, 3]) }
  end

  def test_missing_intercept_column_raises
    assert_raises(Regression::InvalidDataError) { Regression.new([[2, 1], [3, 2], [4, 3]], [1, 2, 3]) }
  end

  def test_collinear_columns_raise
    xs = [[1, 1, 2], [1, 2, 4], [1, 3, 6], [1, 4, 8]]
    assert_raises(Regression::InvalidDataError) { Regression.new(xs, [1, 2, 3, 4]) }
  end

  def test_too_few_observations_raise
    assert_raises(Regression::InvalidDataError) { Regression.new([[1, 1], [1, 2]], [1, 2]) }
  end

  def test_non_numeric_values_raise
    assert_raises(Regression::InvalidDataError) { Regression.new([[1, 1], [1, 'a'], [1, 3]], [1, 2, 3]) }
  end

  def test_empty_input_raises
    assert_raises(Regression::InvalidDataError) { Regression.new([], []) }
  end

  def test_wrong_length_prediction_row_raises
    assert_raises(ArgumentError) { @model.estimate([1, 40]) }
  end

  def test_invalid_probability_raises
    assert_raises(ArgumentError) { @model.quantile(POINT, 1.5) }
    assert_raises(ArgumentError) { @model.prediction_interval(POINT, 0) }
  end

  def test_intercept_only_model
    model = Regression.new([[1], [1], [1]], [1, 2, 3])
    assert_in_delta 2.0, model.coefficients[0], 1e-12
    assert_nil model.f_statistic
    refute model.significant?
  end
end
