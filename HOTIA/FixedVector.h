#pragma once
#include <array>

template <typename Ty, size_t Capacity>
class FixedVector
{
public:
	FixedVector() {}

	size_t Size() const
	{
		return size;
	}

	void Push(const Ty& val)
	{
		data[size] = val;
		size++;
	}

	Ty& operator[](size_t idx)
	{
		return data[idx];
	}

	const Ty& operator[](size_t idx) const
	{
		return data[idx];
	}

protected:
	size_t size = 0;
	std::array<Ty, Capacity> data;
};