// Trial: advances a simulation in a thread of its own, without the lock of Python.
// Sofa.Simulation.animate keeps this lock during the whole step.
#include <pybind11/pybind11.h>
#include <sofa/core/objectmodel/BaseComponent.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/simulation/task/MainTaskSchedulerFactory.h>
#include <sofa/simulation/task/MainTaskSchedulerRegistry.h>
#include <sofa/simulation/task/TaskScheduler.h>

#include <chrono>
#include <condition_variable>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>

namespace
{

using sofa::simulation::MainTaskSchedulerFactory;
using sofa::simulation::Node;

class Worker
{
public:
    // The task scheduler only accepts tasks from the thread that created it, and only this thread can stop it.
    Worker() : m_thread([this] { loop(); })
    {
        run([] { MainTaskSchedulerFactory::createInRegistry()->init(0); });
        wait();
    }

    void run(std::function<void()> job)
    {
        {
            std::unique_lock lock(m_mutex);
            m_event.wait(lock, [this] { return !m_job; });
            m_job = std::move(job);
        }
        m_event.notify_all();
    }

    void wait()
    {
        std::unique_lock lock(m_mutex);
        m_event.wait(lock, [this] { return !m_job; });
        if (m_error)
            std::rethrow_exception(std::exchange(m_error, nullptr));
    }

    ~Worker()
    {
        // The registry is emptied here: runSofa would do it from the main thread, and wait for ever.
        run([this]
        {
            MainTaskSchedulerFactory::createInRegistry()->stop();
            sofa::simulation::MainTaskSchedulerRegistry::clear();
            m_closing = true;
        });
        m_thread.join();
    }

    double lastDuration() const { return m_duration; }

private:
    void loop()
    {
        while (!m_closing)
        {
            std::unique_lock lock(m_mutex);
            m_event.wait(lock, [this] { return bool(m_job); });
            lock.unlock();
            const auto start = std::chrono::steady_clock::now();
            std::exception_ptr error;
            try { m_job(); }
            catch (...) { error = std::current_exception(); }
            lock.lock();
            m_duration = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            m_error = error;
            m_job = nullptr;
            lock.unlock();
            m_event.notify_all();
        }
    }

    std::mutex m_mutex;
    std::condition_variable m_event;
    std::function<void()> m_job;
    std::exception_ptr m_error;
    double m_duration { 0. };
    bool m_closing { false };
    std::thread m_thread;  // last: it uses the other members
};

std::unique_ptr<Worker> worker;

/// Stops the thread when the scene is unloaded.
class Closing : public sofa::core::objectmodel::BaseComponent
{
public:
    SOFA_CLASS(Closing, sofa::core::objectmodel::BaseComponent);
    void cleanup() override { worker.reset(); }
};

} // namespace

PYBIND11_MODULE(background, m)
{
    namespace py = pybind11;
    using Unlocked = py::call_guard<py::gil_scoped_release>;
    m.def("open", [](Node* root)
    {
        worker = std::make_unique<Worker>();
        root->addObject(sofa::core::objectmodel::New<Closing>());
    }, Unlocked());
    m.def("start", [](Node* node, double dt, int count)
    {
        worker->run([node = Node::SPtr(node), dt, count]
        {
            for (int i = 0; i < count; ++i)
                sofa::simulation::node::animate(node.get(), dt);
        });
    }, Unlocked());
    m.def("wait", [] { worker->wait(); return worker->lastDuration(); }, Unlocked());
}
