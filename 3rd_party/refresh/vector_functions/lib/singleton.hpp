#pragma once

namespace refresh 
{
    template<typename Derived>
    class singleton {
    public:
        static Derived& instance() {
            static Derived inst;
            return inst;
        }
        singleton(const singleton&) = delete;
        singleton& operator=(const singleton&) = delete;
    protected:
        singleton() = default;
    };

    template<typename... Mixins>
    struct mixin_base : public Mixins... {};
}