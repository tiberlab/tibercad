/*
 * This file is part of tiberCAD.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file TiberModelObject.h
 * \brief Public tiberCAD API header.
 *
 * \note This header is part of the public tiberCAD API.
 *       API version: 3.5
 */


#ifndef TC_TIBERMODELOBJECT_H
#define TC_TIBERMODELOBJECT_H

#include "tibercad/base/ModelOptions.h"
#include "tibercad/base/Initializer.h"
#include "tibercad/base/Variable.h"
#include "tibercad/io/Database.h"
#include "tibercad/base/tiber_dll.h"
#include "tibercad/base/libMeshDefs.h"

// For debugging
#include "libmesh/reference_counted_object.h"

#include <initializer_list>
#include <memory>
#include <type_traits>


// stringify
#ifndef xstr
#define xstr(a) stringify(a)
#endif
#ifndef stringify
#define stringify(a) #a
#endif


#ifndef MODULENAME
#define MODULENAME
#endif


template <typename T> class InitializerBase;


//! The base class for all TiberCAD model classes
/*!
 * TiberCAD model classes are classes derived from:
 * \li PhysicalModel
 * \li BoundaryProperties
 * \li SimulationInterface
 */
class TiberModelObject
  : public libMesh::ReferenceCountedObject<TiberModelObject>
{

  public:

    //! Destructor
    virtual ~TiberModelObject(void);

    //! Set options for this model
    /*!
     * The options are stored internally and are accessible through
     * special methods.
     * Options have to be specified at creation time.
     */
    void set_options(const ModelOptions& options, bool add = false);

    //! Get the options for this model
    const ModelOptions& get_options(void) const;


    //! Get the options for this model
    ModelOptions& get_options(void);


    //! Values and defaults resolved by the by-reference reader
    const ModelOptions& get_effective_options() const;

    //! Set the name of a model
    /*!
     * If for some reason the automatically assigned name from 
     * the input file is usnuitable, this method can be used
     * to reassign a new name.
     */
    void set_name(const std::string& name);


    //! Get the user defined name of this model
    /*!
     * This is the name of the model/simulations as read from the input file.
     */
    const std::string& get_name(void) const;


    //! Destroy an object
    /*!
     * \param p the pointer to the object to destroy
     */
    static void destroy(TiberModelObject* p);


  protected:


    //! The creation method signature
    typedef TiberModelObject* (*create_t)(const ModelOptions&);


    //! The destruction method signature
    typedef void (*destroy_t)(TiberModelObject*);


    //! The constructor
    /*!
     * \param options the options to be assigned to this object
     */
    explicit TiberModelObject(const ModelOptions& options);


    //! Try to create an object from a dynamic link library
    /*!
     * \param name the name of the library <c>lib</c><it>name</it><c>.so</c>
     * \param options the options to pass to the object (which could be used to
     *   create different objects depending on the options)
     *
     * \return \c nullptr if it could not find the library
     *
     */
    template <typename T>
    static T* create_from_library(const std::string& name,
        const ModelOptions& options = ModelOptions());


    //! Create an object from a given creator function
    static TiberModelObject* create_from_function(create_t create, destroy_t destroy,
        const ModelOptions& options = ModelOptions());


    //! Create as a clone from a given object
    /*! \param handle a pointer to hold any object needed in the class implementation
     *   of the creation method.
     */
    template <typename T>
    static T* create_from_object(const T* other);


    //! Tells if a parameter has been specified in the input file
    /*!
     * \param name the parameter name
     * \param override do or do not override from other places (if
     *   implemented)
     */
    bool has_parameter(const std::string& name,
        bool override = true) const;


    //! Tells if an option has been specified in the input file
    /*!
     * \param name the option name
     * \param override do or do not override from other places (if
     *   implemented)
     */
    bool has_option(const std::string& name,
        bool override = true) const;


    //! Read a constant option into an initialized destination
    template <typename T>
    void read_const_option(const std::string& name, T& value) const;

    //! Read a material value and apply input overrides
    template <typename T>
    void read_const_option(const std::string& name, T& value, const Database& database,
        bool required = false) const;

    //! Read a carrier coefficient, with optional runtime binding
    void read_option(const std::string& name, double& value, const Database& database,
        std::size_t carrier, bool required,
        std::initializer_list<std::string> input_aliases = {});

    //! Read a fixed carrier coefficient from a scalar or an electron/hole pair
    void read_const_option(const std::string& name, double& value, const Database& database,
        std::size_t carrier, bool required);

    //! Read a scalar into a member that can be bound to a runtime variable
    //! The reader takes ownership of the optional initializer.
    template <typename T>
    void read_option(const std::string& name, T& value,
        InitializerBase<T>* initfunc = nullptr);

    //! Read a bindable scalar with a material fallback
    template <typename T>
    void read_option(const std::string& name, T& value, const Database& database,
        bool required = false, InitializerBase<T>* initfunc = nullptr);

    //! Save the resolved material set for the effective options.
    void record_parameter_set(const Database& database) const;

    //! Get a parameter
    /*!
     * Parameters are basically the same as options (cf. get_option())
     * , but they can be variables.
     *
     * \param name the parameter name
     * \param variable the variable where the value will be put
     * \param override do or do not override from other places (if
     *   implemented)
     *
     * \par Example:
     *  Assume you have a class \c MyClass inherited from TiberModelObject
     *  which has a member \c _var that you want to be able to use as
     *  variable and which needs initialization each time you set its value.
     *  \code
     *  class MyClass : public TiberModelObject
     *  {
     *    public:
     *      void init(void);
     *
     *      void prepare(void);
     *
     *    private:
     *      int _var;
     *  };
     *
     *  void MyClass::prepare(void)
     *  {
     *    get_parameter("myParameter", _var, true, initializer(&MyClass::init));
     *  }
     *  \endcode
     */
    template <typename T>
    void get_parameter(const std::string& name, T& variable,
        bool override = true, InitializerBase<T>* initfunc = nullptr);


    //! Get a parameter which is a vector of values (of the same type)
    /*
     * \param name the name of the option
     * \param vec the vector, where the values will be stored. \c vec can
     * contain default values, but it's size will be changed according to
     * the vector found in the options.
     */
    template <typename T>
    void get_parameter(const std::string& name, std::vector<T>& vec,
        bool override = true);


    //! Get an option
    /*!
     * Options cannot be variables.
     *
     * \param name the parameter name
     * \param variable the variable where the value will be put
     * \param override do or do not override from other places (if
     *   implemented)
     */
    template <typename T>
    T get_option(const std::string& name, T default_value, bool override = true) const;


    //! Get a string option with default given as const char
    std::string get_option(const std::string& name,
        const char* default_value,
        bool override = true) const;


    //! Get an option which is a vector of values
    template <typename T>
    void get_option(const std::string& name, std::vector<T>& vec, bool override = true) const;


    //! Get an option which is a set of values
    template <typename T>
    void get_option(const std::string& name, std::set<T>& vec, bool override = true) const;


    //! Get an option which is a vector of values
    void get_option(const std::string& name, libMesh::RealVectorValue& vec,
        bool override = true) const;


    //! Get an option which is a vector of values
    void get_option(const std::string& name, libMesh::RealTensor& vec, bool override = true) const;


    //! Get an option as a Point
    void get_option(const std::string& name, Point& point,
        bool override = true) const;


    //! To override a parameter string from a strange location
    /*!
     * Normally parameters/options are read only from the local
     * ModelOptions object. Implement this method if you want to
     * override from other sources.
     *
     * \param name the name of the parameter
     * \param s the currently assigned string
     */
    virtual bool override_parameter_string(const std::string& name,
        std::string& s) const;


    //! Create an initializer functor from a member function
    template <class C, typename T = double>
    InitializerBase<T>* initializer(void (C::*func)(void));


    //! Create an initializer functor from a member function
    template <class C, typename T>
    InitializerBase<T>* initializer(void (C::*func)(T&));



  private:


    //! The type for library handles
    typedef void* libhandle_t;


    //! Don't allow default constructor
    TiberModelObject(void) = delete;


    //! Don't allow copy construction
    TiberModelObject(const TiberModelObject& other) = delete;


    //! Don't allow assignment operator
    TiberModelObject& operator=(const TiberModelObject& rhs) = delete;


    //! Try to create an object from a dynamic link library
    /*!
     * \param name the name of the library <c>lib</c><it>name</it><c>.so</c>
     * \param options the options to pass to the object (which could be used to
     * \return \c NULL if library cannot be opened
     */
    static TiberModelObject* _create_from_library(const std::string& name,
        const ModelOptions& options) TC_DLLOCAL;


    //! Try to create as a clone from an existing object
    /*! \param handle a pointer to hold any object needed in the class implementation
     *   of the creation method.
     */
    static TiberModelObject* _create_from_object(const TiberModelObject* other) TC_DLLOCAL;


    bool find_input_value(const std::string& name, std::string& text,
        bool allow_variable_syntax, bool allow_empty) const;

    void record_binding(const std::string& name, const std::string& expression) const;

    template <typename T>
    void read_bindable_scalar(const std::string& name, T& value,
        InitializerBase<T>* initfunc, const Database* database, bool required);

    void read_carrier_coefficient(const std::string& name, double& value,
        const Database& database, std::size_t carrier, bool required, bool allow_binding,
        std::initializer_list<std::string> input_aliases);

    mutable ModelOptions _effective_options;

    //! The options for this model as read from the input file
    ModelOptions _options;


    //! The library handle for this object
    libhandle_t _libhandle;


    //! The creation method for this object
    create_t _create;


    //! The destruction method for this object
    destroy_t _destroy;


    //! A user defined name for this model
    /*!
     * The name is assigned from the ModelOptions.
     */
    std::string _name;

};



//
// inline members
//



inline
void
TiberModelObject::set_options(const ModelOptions& options, bool add)
{
  _effective_options.clear();
  if (add)
    _options += options;
  else
    _options = options;
}


inline
bool
TiberModelObject::has_option(const std::string& name, bool override) const
{
  return has_parameter(name, override);
}



inline
const ModelOptions&
TiberModelObject::get_options(void) const
{
  return _options;
}


inline
ModelOptions&
TiberModelObject::get_options(void)
{
  return _options;
}




inline
const ModelOptions&
TiberModelObject::get_effective_options() const
{
  return _effective_options;
}


template <typename T>
void
TiberModelObject::read_const_option(const std::string& name, T& value) const
{
  std::string text;
  constexpr bool is_string = std::is_same_v<T, std::string>;
  if (find_input_value(name, text, false, is_string))
    ModelOptions::assign_value(text, value);
  _effective_options.set_option(name, value);
  record_binding(name, "");
}


template <typename T>
void
TiberModelObject::read_const_option(const std::string& name, T& value,
    const Database& database, bool required) const
{
  std::string text;
  constexpr bool is_string = std::is_same_v<T, std::string>;
  if (find_input_value(name, text, false, is_string))
    ModelOptions::assign_value(text, value);
  else if (required || database.has_value(name))
    database.read_option(name, value, required);
  _effective_options.set_option(name, value);
  record_binding(name, "");
  record_parameter_set(database);
}


template <typename T>
void
TiberModelObject::read_option(const std::string& name, T& value,
    InitializerBase<T>* initfunc)
{
  read_bindable_scalar(name, value, initfunc, nullptr, false);
}


template <typename T>
void
TiberModelObject::read_option(const std::string& name, T& value,
    const Database& database, bool required, InitializerBase<T>* initfunc)
{
  read_bindable_scalar(name, value, initfunc, &database, required);
}


template <typename T>
void
TiberModelObject::read_bindable_scalar(const std::string& name, T& value,
    InitializerBase<T>* initfunc, const Database* database, bool required)
{
  std::unique_ptr<InitializerBase<T>> initializer(initfunc);
  std::string text;
  const bool from_input = find_input_value(name, text, true,
      std::is_same_v<T, std::string>);
  const bool binding = from_input && VariableValue::check_string(text);

  if (database != nullptr && (!from_input || binding) &&
      ((required && !from_input) || database->has_value(name)))
    database->read_option(name, value, required && !from_input);

  if (binding)
    VariableValue::check_and_register(text, value, this, initializer.release());
  else
  {
    if (from_input)
      ModelOptions::assign_value(text, value);
    if (initializer)
      (*initializer)(value);
  }

  _effective_options.set_option(name, value);
  if (database != nullptr)
    record_parameter_set(*database);
  record_binding(name, binding ? text : std::string());
}


inline
const std::string&
TiberModelObject::get_name(void) const
{
  return _name;
}



inline
void
TiberModelObject::set_name(const std::string& name)
{
  _name = name;
}



inline
bool
TiberModelObject::override_parameter_string(const std::string&,
        std::string&) const
{
  return false;
}





template <class C, typename T>
inline
InitializerBase<T>*
TiberModelObject::initializer(void (C::*func)(void))
{
  return new Initializer<C, T>(static_cast<C*>(this), func);
}


template <class C, typename T>
inline
InitializerBase<T>*
TiberModelObject::initializer(void (C::*func)(T&))
{
  return new Initializer<C, T>(static_cast<C*>(this), func);
}


template <typename T>
inline
T*
TiberModelObject::create_from_library(const std::string& name,
    const ModelOptions& options)
{
#ifdef TC_BUILD_TIBER_MODULES
  return dynamic_cast<T*>(_create_from_library(name, options));
#else
  return nullptr;
#endif
}

template <typename T>
inline
T*
TiberModelObject::create_from_object(const T* other)
{
#ifdef TC_BUILD_TIBER_MODULES
  return dynamic_cast<T*>(_create_from_object(other));
#else
  return nullptr;
#endif
}

#endif /* _TIBERMODELOBJECT_H_ */
