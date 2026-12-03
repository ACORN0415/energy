#include <cuda_runtime.h>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int block_size = 256;

__global__ void permute_dot(const double *a, const double *b, const int *orders,
                            double *output, int n)
{
    const int *order = orders + size_t(blockIdx.x) * n;
    const size_t count = size_t(n) * n;
    double value = 0.0;
    for (size_t i = threadIdx.x; i < count; i += blockDim.x) {
        const int row = i / n;
        const int col = i % n;
        value += a[i] * b[size_t(order[row]) * n + order[col]];
    }
    __shared__ double sums[block_size];
    sums[threadIdx.x] = value;
    __syncthreads();
    for (int stride = block_size / 2; stride > 0; stride /= 2) {
        if (threadIdx.x < stride)
            sums[threadIdx.x] += sums[threadIdx.x + stride];
        __syncthreads();
    }
    if (threadIdx.x == 0)
        output[blockIdx.x] = sqrt(sums[0] / count);
}

void check(cudaError_t status)
{
    if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
}

template <typename T>
class Buffer {
public:
    explicit Buffer(size_t count) : bytes(count * sizeof(T)) { check(cudaMalloc(&ptr, bytes)); }
    ~Buffer() { cudaFree(ptr); }
    Buffer(const Buffer &) = delete;
    Buffer &operator=(const Buffer &) = delete;
    void upload(const std::vector<T> &values) {
        check(cudaMemcpy(ptr, values.data(), bytes, cudaMemcpyHostToDevice));
    }
    T *ptr = nullptr;
private:
    size_t bytes;
};

class Event {
public:
    Event() { check(cudaEventCreate(&event)); }
    ~Event() { cudaEventDestroy(event); }
    Event(const Event &) = delete;
    Event &operator=(const Event &) = delete;
    cudaEvent_t event = nullptr;
};

template <typename T>
void read(std::istream &stream, std::vector<T> &data)
{
    if (!stream.read(reinterpret_cast<char *>(data.data()), data.size() * sizeof(T)))
        throw std::runtime_error("Incomplete binary benchmark input");
}

using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

int main(int argc, char **argv)
{
    try {
        if (argc != 4)
            throw std::runtime_error("Usage: gpu-permutations input.bin latency.csv result.bin");
        std::ifstream input(argv[1], std::ios::binary);
        std::vector<int> dims(2);
        read(input, dims);
        const int n = dims[0], reps = dims[1];
        if (n < 1 || reps < 1)
            throw std::runtime_error("Positive dimensions required");
        const size_t cells = size_t(n) * n;
        std::vector<double> a(cells), b(cells), output(reps);
        std::vector<int> orders(size_t(n) * reps);
        read(input, a);
        read(input, b);
        read(input, orders);
        for (int index : orders)
            if (index < 0 || index >= n)
                throw std::runtime_error("Permutation index out of bounds");
        std::ofstream log(argv[2]);
        log.exceptions(std::ios::badbit | std::ios::failbit);
        log << "iteration,total_ms,h2d_ms,kernel_ms,d2h_ms\n" << std::setprecision(9);
        for (int repeat = 0; repeat <= 5; ++repeat) {
            auto start = Clock::now();
            double h2d, d2h;
            float kernel;
            {
                Buffer<double> ga(cells), gb(cells), result(reps);
                Buffer<int> permutations(orders.size());
                Event before, after;
                auto transfer = Clock::now();
                ga.upload(a);
                gb.upload(b);
                permutations.upload(orders);
                h2d = elapsed(transfer);
                check(cudaEventRecord(before.event));
                permute_dot<<<reps, block_size>>>(ga.ptr, gb.ptr, permutations.ptr, result.ptr, n);
                check(cudaGetLastError());
                check(cudaEventRecord(after.event));
                check(cudaEventSynchronize(after.event));
                check(cudaEventElapsedTime(&kernel, before.event, after.event));
                transfer = Clock::now();
                check(cudaMemcpy(output.data(), result.ptr, output.size() * sizeof(double),
                                 cudaMemcpyDeviceToHost));
                d2h = elapsed(transfer);
            }
            log << repeat << ',' << elapsed(start) << ',' << h2d << ',' << kernel << ',' << d2h << '\n';
        }
        std::ofstream result(argv[3], std::ios::binary);
        if (!result.write(reinterpret_cast<const char *>(output.data()), output.size() * sizeof(double)))
            throw std::runtime_error("Cannot write permutation results");
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
